"""Compare initial gas environments at the QUMOND-selected comoving position."""
from contextlib import ExitStack
import json
from pathlib import Path
import struct
import sys

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter

from lcdm_g434_music_replay import open_field, read_plane


def parent(root, center):
    path = root/"zoom/ics/level_008/ic_deltab"
    with ExitStack() as stack:
        stream, raw, shape = open_field(stack, path)
        if shape != (256,)*3 or any(struct.unpack("<3i9f", raw)[4:7]):
            raise ValueError("Expected a periodic full parent box")
        delta = np.stack([read_plane(stream, 256**2, path) for _ in range(256)]).reshape(shape).T
    smoothed = gaussian_filter(delta.astype(float), 1., mode="wrap")
    cell = np.floor(center*256).astype(int)
    np.testing.assert_allclose(cell + .5, center*256, atol=1e-8, rtol=0)
    peaks = np.argwhere(smoothed == maximum_filter(smoothed, 3, mode="wrap"))
    values = smoothed[tuple(peaks.T)]
    dist2 = np.sum(((peaks-cell+128)%256-128)**2, axis=1)
    nearest = np.lexsort((-values, dist2))[0]
    here = smoothed[tuple(cell)]
    return dict(target_cell_xyz=cell.tolist(), smoothed_delta=here,
                volume_fraction_higher=float(np.mean(smoothed>here)),
                nearest_peak_xyz=peaks[nearest].tolist(), nearest_peak_delta=values[nearest],
                distance_cells=float(np.sqrt(dist2[nearest])),
                nearest_peak_rank=1+int(np.count_nonzero(values>values[nearest])), peak_count=len(peaks))


def fine(root, center, expected):
    # All radii refer to the same comoving centre, even when the LCDM peak moves.
    folder = root/"zoom/ics/level_013"
    with ExitStack() as stack:
        paths = [folder/("ic_"+name) for name in ("refmap","deltab","velbx","velby","velbz")]
        fields = [open_field(stack, path) for path in paths]
        stream, raw, shape = fields[0]
        if any(h != raw for _, h, _ in fields):
            raise ValueError("Inconsistent fine headers")
        nx, ny, nz = shape
        dx, ox, oy, oz, a = struct.unpack("<3i9f", raw)[3:8]
        np.testing.assert_allclose(a, .01, atol=1e-9, rtol=0)
        origin = np.array([ox, oy, oz])/dx
        np.testing.assert_allclose(origin, np.rint(origin), atol=.001, rtol=0)
        local = center*8192 - np.rint(origin)
        if min(np.minimum(local, np.array(shape)-local)) < 192:
            raise ValueError("Aperture exceeds fine patch")
        x = np.arange(nx)[None,:]+.5-local[0]
        y = np.arange(ny)[:,None]+.5-local[1]
        totals = np.zeros((3,10))
        radial = np.zeros(3)
        marked = 0
        for i in range(nz):
            z = i+.5-local[2]
            r = np.sqrt(x*x+y*y+z*z)
            mask, delta, vx, vy, vz = [
                read_plane(s, nx*ny, path).reshape(ny,nx).astype(float)
                for (s, _, _), path in zip(fields, paths, strict=True)]
            marked += np.count_nonzero(mask)
            if not np.isin(mask, [0,1]).all() or np.any(delta <= -1) or np.any(r == 0):
                raise ValueError("Invalid fine mask, gas density or centre")
            shell = (r//64).astype(int)
            selected = (mask==1) & (shell<3)
            weight = 1+delta
            for j, field in enumerate((np.ones_like(r), mask, delta, weight, vx, vy, vz, x/r, y/r, z/r)):
                if j == 0:
                    totals[:,0] += np.bincount(shell.ravel(), minlength=3)[:3]
                else:
                    w = field if j<4 else weight*field
                    totals[:,j] += np.bincount(shell[selected], w[selected], minlength=3)
            radial += np.bincount(shell[selected], (weight*(vx*x+vy*y+vz*z)/r)[selected], minlength=3)
        if marked != expected or np.any(totals[:,1]<=0):
            raise ValueError("Invalid registered shell coverage")
        bulk = totals[:,4:7].sum(axis=0)/totals[:,3].sum()
        vr = (radial-totals[:,7:10]@bulk)/totals[:,3]
        return dict(dx_comoving_mpc=dx, bulk_kms=bulk.tolist(), shells=[
            dict(r_parent_cells=[2*j,2*j+2], marked_cells=int(t[1]), coverage=t[1]/t[0],
                 mean_delta=t[2]/t[1], radial_peculiar_kms=vr[j]) for j,t in enumerate(totals)])


if __name__ == "__main__":
    q, l = map(Path, sys.argv[1:])
    reg = json.loads((q/"registration.json").read_text())
    center = np.array(reg["shifted_peak_box"])
    expected = reg["levels"]["13"]["marked_cells"]
    if reg["radius_parent_cells"] != 6:
        raise ValueError("Requires the six-cell pilot")
    results = {label:dict(parent=parent(path,center),fine=fine(path,center,expected))
               for label,path in (("qumond",q),("lcdm",l))}
    for x,y in zip(results["qumond"]["fine"]["shells"],results["lcdm"]["fine"]["shells"], strict=True):
        if x["marked_cells"] != y["marked_cells"]:
            raise ValueError("Unequal shell coverage")
    print(json.dumps(results, indent=2, allow_nan=False))
