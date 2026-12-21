"""Compare changes in the initial mass and convergent acceleration at the same octets."""
import io
import json
import os
from contextlib import redirect_stdout
from pathlib import Path
import runpy
import sys

import numpy as np


def replay(folder):
    directory = Path.cwd()
    stream = io.StringIO()
    try:
        os.chdir(folder)
        sys.path.insert(0, str(folder))
        with redirect_stdout(stream):
            state = runpy.run_path("task.py")
        assert json.loads(stream.getvalue()) == json.loads(Path("summary.json").read_text())
    finally:
        sys.path.pop(0)
        os.chdir(directory)
    return state


def extra_mass(folder, reference, old_mask, old_origin):
    """Deposit all additional raw L14 particles which can reach the sampled rectangle."""
    from lcdm_g434_trace_density import grid
    from lcdm_g434_displaced import membership, targets
    def field(key):
        return grid(folder / ("ic_" + key), 99, 14, box_mpc_h=100.)
    mask, origin = field("refmap")
    raw = []
    for axis in "xyz":
        component, off = field("posc" + axis)
        np.testing.assert_array_equal(off, origin)
        assert component.shape == mask.shape
        raw.append(component)
    header = np.fromfile(folder / "ic_poscx", "<f4", count=9, offset=16)
    box = float(header[0])*16384*float(header[7])/100
    np.testing.assert_allclose(box, 100., rtol=1e-6)
    # Include both neighbours in every direction, plus one cell for float32 rounding.
    guard = np.array([np.ceil(max(abs(v.min()),abs(v.max()))*16384/box) + 2 for v in raw], dtype=int)
    low, high = reference.min(0), reference.max(0)+1
    assert np.all(low-guard >= 0) and np.all(high+guard < 16384)
    lo = np.maximum(low-guard, origin)
    hi = np.minimum(high+guard, origin + mask.shape[::-1])
    mass = np.zeros(tuple(high-low))
    n = 0
    sub = tuple(slice(a,b) for a,b in zip(lo-origin,hi-origin))
    for z in range(sub[2].start,sub[2].stop):
        p = np.argwhere(mask[z,sub[1],sub[0]].T)
        xyz = np.column_stack((p+lo[:2],np.full(len(p),z+origin[2])))
        xyz = xyz[~membership(old_mask,old_origin,xyz,16384)[1]]
        n += len(xyz)
        idx = tuple((xyz-origin).T[::-1])
        _, delta = targets(xyz,np.stack([v[idx] for v in raw],axis=1),box,16384)
        offset = np.floor(delta).astype(int)
        fraction = delta-offset
        for c in np.ndindex(2,2,2):
            loc = xyz + offset + c - low
            use = ((loc>=0)&(loc<high-low)).all(axis=1)
            weights = np.where(c,fraction[use],1-fraction[use]).prod(axis=1)
            np.add.at(mass,tuple(loc[use].T),weights)
    return mass[tuple((reference-low).T)], dict(guard=guard.tolist(), candidates=n)


def stats(source, response):
    s = source - source.mean()
    r = response - response.mean()
    ss, rr, sr = np.mean(s*s), np.mean(r*r), np.mean(s*r)
    return dict(mean_source=float(source.mean()), mean_compression=float(response.mean()),
                rms_source=float(np.sqrt(ss)), rms_compression=float(np.sqrt(rr)),
                correlation=float(sr/np.sqrt(ss*rr)) if ss*rr>0 else None,
                fitted_slope=float(sr/ss) if ss>0 else None)


def main(cdm, overlap):
    # Each replay verifies the complete stored numerical report.
    c = replay(cdm)
    f = replay(overlap)
    from lcdm_g434_trace_density import grid
    new, old, take = f["new"], f["old"], f["take"]
    cells = old["reference"]
    np.testing.assert_array_equal(new["reference"].reshape(-1,8,3)[take].reshape(-1,3), cells)
    loc = tuple((cells-c["lower"]).T)
    common = [field[loc] for field in (c["a"],c["b"])]
    folder = (cdm/"zoom/l/ics/level_014")
    mask, origin = grid(cdm/"zoom/original/l/ics/level_014/ic_refmap",99,14,box_mpc_h=100.)
    added, guard = extra_mass(folder,cells,mask,origin)
    assert len(cells)==140544 and np.all(added>=0)
    fb = float(np.float32(.0493017))/float(np.float32(.315))
    # Convert -div(g) times one cell width to contrast units using 4*pi*G*rho_mean.
    a, length_cm, _ = old["units"]
    h0 = 67.36e5/3.08e24
    coefficient = 1.5*h0*h0*.315/a**3 * length_cm/100/16384
    gas = [table["delta"]["l"][index].mean(axis=1)*fb for table,index in ((old,slice(None)),(new,take))]
    mass = [(v.reshape(-1,8).mean(axis=1)-1)*(1-fb) for v in (common[0],common[1]+added)]
    compression = [table["gradient"](table["internal"](table["forces"]["l"][index]))/coefficient
                   for table,index in ((old,slice(None)),(new,take))]
    delta_gas = gas[1]-gas[0]
    delta_common = ((common[1]-common[0])*(1-fb)).reshape(-1,8).mean(axis=1)
    delta_new = added.reshape(-1,8).mean(axis=1)*(1-fb)
    delta_cdm = mass[1]-mass[0]
    np.testing.assert_allclose(delta_cdm,delta_common+delta_new,atol=1e-15)
    response = compression[1]-compression[0]
    report = {}
    for name,sel in f["regions"].items():
        change = {label:stats(field[sel],response[sel]) for label,field in
                  (("common_cdm",delta_common),("all_raw_cdm",delta_cdm),("gas",delta_gas),
                   ("total_raw",delta_gas+delta_cdm))}
        old_sum = gas[0]+mass[0]
        new_sum = gas[1]+mass[1]
        report[name] = dict(octets=int(sel.sum()), added_cdm_octets=int(np.sum(delta_new[sel]>0)),
                            added_mean=float(delta_new[sel].mean()),
                            sphere=stats(old_sum[sel],compression[0][sel]),
                            ellipsoid=stats(new_sum[sel],compression[1][sel]),change=change)
    return dict(coefficient_ms2_per_contrast=coefficient, omega_b_fraction=fb,
                expanded_search=guard, regions=report)


if __name__=="__main__":
    print(json.dumps(main(*(Path(p).resolve(strict=True) for p in sys.argv[1:])),indent=2,allow_nan=False))
