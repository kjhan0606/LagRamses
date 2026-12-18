"""Compare parent-scale z99 matter environments around the selected gas peak."""
from contextlib import ExitStack
import json
from pathlib import Path
import struct
import sys

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter

from lcdm_g434_trace_density import grid
from lcdm_g434_music_replay import open_field, read_plane

N = 256


def cic(rho, xyz):
    # Positions are in cell units relative to the centre of cell (0,0,0).
    lower = np.floor(xyz).astype(int)
    fraction = xyz - lower
    for corner in np.ndindex(2, 2, 2):
        index = (lower + corner) % len(rho)
        weight = np.prod(np.where(corner, fraction, 1-fraction), axis=1)
        np.add.at(rho, tuple(index.T), weight)


def describe(delta, target, sigma):
    smooth = gaussian_filter(delta, sigma, mode="wrap")
    local = smooth[tuple(target)]
    peak = np.argwhere(smooth == maximum_filter(smooth, 2*sigma+1, mode="wrap"))
    values = smooth[tuple(peak.T)]
    d2 = np.sum(((peak-target+N//2)%N-N//2)**2, axis=1)
    nearest = np.lexsort((-values,d2))[0]
    within = d2 <= 36
    return dict(delta=local, rms=smooth.std(), volume_fraction_higher=float(np.mean(smooth>local)),
                nearest_peak=peak[nearest].tolist(), distance_cells=float(np.sqrt(d2[nearest])),
                nearest_rank=1+int((values>values[nearest]).sum()), total_peaks=len(peak),
                peaks_within_six=int(within.sum()),
                highest_within_six=float(values[within].max()) if within.any() else None)


def main(q, l):
    test = np.zeros((8,8,8))
    cic(test, np.array([[-.5,-.5,-.5],[0.,0.,0.]]))
    np.testing.assert_array_equal([test.sum(),test[0,0,0],test[7,7,7]], [2.,1.125,.125])
    center = np.array(json.loads((q/"registration.json").read_text())["shifted_peak_box"])
    target = np.floor(center*N).astype(int)
    folder = l/"zoom/ics/level_008"
    with (folder/"ic_deltab").open("rb") as stream:
        header = struct.unpack("<i3i9fi", stream.read(56))
    box = N*header[4]*header[11]/100
    np.testing.assert_allclose(box,25,rtol=1e-6)
    fb = header[12]/header[9]
    fields = []
    for name in ("deltab","poscx","poscy","poscz"):
        field, origin = grid(folder/("ic_"+name),99,8)
        if field.shape != (N,)*3 or origin.any() or not np.isfinite(field).all():
            raise ValueError("Unexpected parent field")
        fields.append(field)
    gas = fields[0].T.astype(float)
    dm = np.zeros_like(gas)
    yy, xx = np.indices((N,N))
    for z in range(N):
        xyz = np.stack([xx,yy,np.full_like(xx,z)],axis=-1).reshape(-1,3)
        shift = np.column_stack([field[z].ravel() for field in fields[1:]])
        shift = (shift.astype(float)/box).astype(np.float32).astype(float)
        cic(dm,xyz+N*shift)
    np.testing.assert_allclose(dm.sum(),N**3,atol=1e-6,rtol=0)
    dm -= 1
    total = fb*gas+(1-fb)*dm
    result = dict(target=target.tolist(), gas_fraction=fb, box_mpc_h=box)
    qpath = q/"zoom/ics/level_008/ic_deltab"
    with ExitStack() as stack:
        stream, raw, shape = open_field(stack,qpath)
        info = struct.unpack("<3i9f", raw)
        if info[:8] != header[1:9] or shape != (N,)*3:
            raise ValueError("QUMOND parent registration differs")
        qgas = np.stack([read_plane(stream,N*N,qpath) for _ in range(N)]).reshape(shape).T.astype(float)
    for name, delta in (("qumond_gas",qgas), ("lcdm_gas", gas), ("lcdm_cdm", dm), ("lcdm_total", total)):
        result[name] = {s:describe(delta,target,s) for s in (1,2,4)}
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
