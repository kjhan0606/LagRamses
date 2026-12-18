"""Gas specific angular momentum and linear velocity gradients in the fixed initial mask."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g434_initial_velocity import velocity
from g434_matched_density import grafic_density
from g434_matched_thermal import N, LEVEL, CHUNK, refmap
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates


def cross_sum(a):
    return np.array([a[1,2]-a[2,1], a[2,0]-a[0,2], a[0,1]-a[1,0]])


def moments(mass, pos, vel):
    points = np.column_stack((np.ones(len(mass)), pos, vel))
    return (points.T * mass) @ points


def analyze(t):
    assert np.isfinite(t).all() and t[0,0] > 0
    t = t/t[0,0]
    cov = t[1:,1:] - np.outer(t[0,1:], t[0,1:])
    xx, xv = cov[:3,:3], cov[:3,3:]
    assert np.linalg.eigvalsh(xx).min()>0
    # Row vectors, v = x @ A. Least squares gives xx @ A = xv.
    a = np.linalg.solve(xx, xv)
    symmetric = (a+a.T)/2
    j = cross_sum(xv)
    js = cross_sum(xx @ symmetric)
    jr = cross_sum(xx @ (a-symmetric))
    np.testing.assert_allclose(j, js+jr, rtol=1e-10, atol=1e-11)
    return dict(j=j.tolist(), magnitude=float(np.linalg.norm(j)), shear=js.tolist(),
                antisymmetric=jr.tolist(), shear_norm=float(np.linalg.norm(js)),
                antisymmetric_norm=float(np.linalg.norm(jr)), bulk=t[0,4:].tolist(),
                velocity_rms=float(np.sqrt(np.trace(cov[3:,3:]))))


def check():
    x = np.array([[1,0,0],[0,2,0],[0,0,3],[-1,0,0],[0,-2,0],[0,0,-3]], dtype=float)
    for v, zero in ((np.cross([0,0,1],x), "shear"), (x[:,[1,0,2]], "antisymmetric")):
        ans = analyze(moments(np.ones(6), x+5, v-2))
        np.testing.assert_allclose(ans["j"], np.cross(x,v).mean(axis=0), atol=1e-12)
        np.testing.assert_allclose(ans[zero], 0, atol=1e-12)
        assert ans["magnitude"]>.5


def snapshot(path, mask, stats, *, collect=None):
    reference = stats["regions"]["initial_zoom_mask"]
    native = np.zeros((7,7))
    coarse = np.zeros_like(native)
    coverage = np.zeros(N**3, dtype=np.int64)
    with h5py.File(path) as data:
        h = data["header"].attrs
        np.testing.assert_allclose(h["aexp"].item(), stats["aexp"], rtol=1e-12, atol=0)
        last = int(h["nlevelmax"].item())
        assert h["levelmin"].item()==LEVEL and LEVEL<=last<=13 and h["boxlen"].item()==1
        for lev in range(LEVEL,last+1):
            label = f"level_{lev}"
            if label not in data["amr"]:
                continue
            amr, hydro = data["amr"][label], data["hydro"][label]
            count = len(amr["xg_1"])
            for start in range(0,count,CHUNK):
                end = min(count,start+CHUNK)
                slab = slice(start*8,end*8)
                flags = amr["son_flag"][slab].reshape(-1,8)
                assert np.isin(flags,[0,1]).all()
                grid, child = np.nonzero(flags==0)
                centers = np.column_stack([amr[f"xg_{i}"][start:end] for i in (1,2,3)])
                leaf = 2*grid_parent_coordinates(centers,lev)[grid]+CHILD_BITS[child]
                base = leaf >> (lev-LEVEL)
                take = mask[tuple(base.T)]
                if not take.any():
                    continue
                leaf, base = leaf[take], base[take]
                np.add.at(coverage, np.ravel_multi_index(base.T, mask.shape), 8**(last-lev))
                state = np.column_stack([hydro[f"uold_{i}"][slab].reshape(-1,8)[grid[take],child[take]]
                                         for i in (1,2,3,4)])
                mass = state[:,0]/8**lev
                assert mass.min()>0
                vel = state[:,1:]/state[:,:1]*stats["unit_velocity_kms"]
                box = stats["physical_box_kpc"]
                if collect is not None:
                    collect(base, ((leaf+.5)/2**lev-.5)*box, mass, vel, 8.**(-lev))
                native += moments(mass, ((leaf+.5)/2**lev-.5)*box, vel)
                coarse += moments(mass, ((base+.5)/N-.5)*box, vel)
    np.testing.assert_array_equal(coverage.reshape(mask.shape), mask*8**(last-LEVEL))
    np.testing.assert_allclose(native[0,0], reference["gas_mass_code"], rtol=1e-9, atol=0)
    result = analyze(native)
    np.testing.assert_allclose(result["bulk"], reference["bulk_velocity_kms"], rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(result["velocity_rms"], reference["rms_about_bulk_kms"], rtol=1e-9)
    # Coarse lever arms preserve total parent momentum, including all child contributions.
    parent = analyze(coarse)
    result["parent_j"] = parent["j"]
    result["lever_arm_fraction"] = float(np.linalg.norm(np.subtract(result["j"],parent["j"]))/result["magnitude"])
    return result


def main():
    check()
    initial = json.loads(Path("initial.json").read_text())
    thermal = [json.loads(Path(f"thermal{i}.json").read_text()) for i in range(2)]
    mask, reg = refmap(Path("l/ic_refmap"))
    other, geom = refmap(Path("q/ic_refmap"))
    np.testing.assert_array_equal(mask,other)
    np.testing.assert_array_equal(reg,geom)
    mask = mask.astype(bool)
    coords = np.argwhere(mask)
    assert len(coords)==15116 and np.ptp(coords,axis=0).max()<N//2
    report = {}
    for i, name in enumerate(("LCDM","QUMOND")):
        root = Path("lq"[i])
        delta, h = grafic_density(root/"ic_deltab")
        vel = np.column_stack([velocity(root/f"ic_velb{axis}",reg,h)[mask] for axis in "xyz"])
        pos = (coords+.5-N/2)*h["cell_mpc"]*1000*h["aexp"]
        ic = analyze(moments(1+delta[mask], pos, vel))
        np.testing.assert_allclose(ic["bulk"],initial[name]["initial_zoom_mask"]["bulk_kms"],atol=1e-12,rtol=1e-10)
        entries = [ic]
        for j, ref in enumerate(thermal):
            np.testing.assert_allclose(ref[name]["aexp"], [.011511148041795,.015019007540725][j], rtol=1e-10,atol=0)
            entries.append(snapshot(Path(sys.argv[1+2*i+j]),mask,ref[name]))
        report[name] = entries
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
