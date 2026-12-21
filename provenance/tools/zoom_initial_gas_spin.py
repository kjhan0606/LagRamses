"""Initial proper specific angular momentum in the traced gas of matched zooms."""
import json
import sys
from pathlib import Path

import numpy as np

from lcdm_g434_trace_density import grid, traced


def measure(seed, cells, ref, model, level):
    directory = seed / model / "ics" / f"level_{level:03d}"
    omega = .315 if model == "l" else .0493017
    mask, origin = grid(directory / "ic_refmap", 99, level, omega_m=omega)
    arrays = []
    for field in ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz"):
        array, offset = grid(directory / field, 99, level, omega_m=omega)
        np.testing.assert_array_equal(offset, origin)
        arrays.append(array)

    width = 2**(level-8)
    # traced() flattens z,y,x blocks in C order.
    child = np.indices((width,)*3).reshape(3,-1)[::-1].T
    parent_centre = cells.mean(axis=0) + .5
    assert np.all(np.ptp(cells,axis=0) < 128), "Trace crosses a periodic seam"
    proper_cell_kpc = 25000 / (.6736 * 100 * 2**level)
    table = ref[f"level_{level}"]
    side = "left" if model == "l" else "right"
    velocity_origin = table["peculiar_velocity_kms"][f"mean_{side}"]
    mass = 0.
    first_r, first_v, first_j = np.zeros((3,3))
    masses, centres, bulk_velocities, internal_j = [], [], [], []
    for start in range(0,len(cells),32):
        parents = cells[start:start+32]
        density, *vel = [traced(mask, a, origin, parents, width) for a in arrays]
        w = 1 + density
        assert np.min(w) > 0
        r = ((parents[:,None,:]-parent_centre)*width + child+.5)*proper_cell_kpc
        v = np.stack(vel,axis=-1)-velocity_origin
        weights = w[:,:,None]
        mu = w.sum(axis=1)
        rc = (weights*r).sum(axis=1)/mu[:,None]
        vc = (weights*v).sum(axis=1)/mu[:,None]
        masses.extend(mu)
        centres.extend(rc)
        bulk_velocities.extend(vc)
        internal_j.extend((weights*np.cross(r-rc[:,None,:],v-vc[:,None,:])).sum(axis=1))
        mass += mu.sum()
        first_r += (mu[:,None]*rc).sum(axis=0)
        first_v += (mu[:,None]*vc).sum(axis=0)
        first_j += (weights*np.cross(r,v)).sum(axis=(0,1))
    np.testing.assert_allclose(mass/table["cells"]-1, table["density_contrast"][f"mean_{side}"][0],
                               rtol=1.e-9,atol=1.e-14)
    centre, bulk = first_r/mass, first_v/mass
    spin = first_j/mass-np.cross(centre,bulk)
    internal = np.sum(internal_j,axis=0)/mass
    orbital = np.average(np.cross(np.asarray(centres)-centre, np.asarray(bulk_velocities)-bulk),
                         weights=masses, axis=0)
    np.testing.assert_allclose(spin, orbital+internal,rtol=1.e-10,atol=1.e-12)
    return dict(j_xyz_kpc_kms=spin.tolist(), j_kpc_kms=float(np.linalg.norm(spin)),
                within_parent_xyz_kpc_kms=internal.tolist(), between_parent_xyz_kpc_kms=orbital.tolist())


def main():
    reports = {}
    for arg in sys.argv[1:]:
        ref = json.loads(Path(arg).read_text())
        seed = Path(ref["seed"])
        points = np.loadtxt(seed/"points.txt")*256
        parents = np.floor(points).astype(int)
        np.testing.assert_allclose(points, parents+.5,atol=1.e-8,rtol=0)
        cells = (parents+ref["shift_xyz"])%256
        assert len(np.unique(cells,axis=0)) == len(cells) == ref["level_8"]["cells"]
        levels = {}
        for level in (8,12):
            l,q = [measure(seed,cells,ref,m,level) for m in ("l","q")]
            norms = l["j_kpc_kms"], q["j_kpc_kms"]
            cosine = np.dot(l["j_xyz_kpc_kms"],q["j_xyz_kpc_kms"])/np.prod(norms)
            assert min(norms)>0 and abs(cosine)<=1+1.e-12
            levels[level] = dict(lcdm=l,qumond=q,ratio_q_over_l=norms[1]/norms[0],
                                 direction_angle_deg=float(np.rad2deg(np.arccos(np.clip(cosine,-1.,1.)))))
        reports[ref["target"]] = levels
    print(json.dumps(reports, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
