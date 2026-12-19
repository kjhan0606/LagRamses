"""Time-step sensitivity of the local contrast. Use the uncalibrated pilot pairs."""
import json
from pathlib import Path

import numpy as np
from peak_parent_shells import replot, save
from peak_reference_aperture_evolution import rows, snapshot_density, stencil


def read_case(folder, nsteps):
    root = Path(folder)
    info = json.loads((root/"summary.json").read_text())
    field, meta = snapshot_density(root/"output_00001/data_00001.h5")
    assert info["steps"] == nsteps and field.min() > -1.
    np.testing.assert_allclose([meta["aexp"],info["aexp"]],.020007157295234,rtol=1.e-10,atol=0)
    np.testing.assert_allclose([meta["boxlen_ini"],meta["omega_b"],meta["omega_m"]],
                               [100.,.0493017,.315 if folder.startswith("l") else .0493017],rtol=1.e-6)
    return field


def means(field, points, offsets):
    out = []
    for start in range(0,len(points),128):
        ix = tuple(((points[start:start+128,None,:]+offsets)%256).transpose(2,0,1))
        out.append(field[ix].mean(axis=1))
    return np.concatenate(out)


pilot = rows("pilot.tsv")
random = [row for row in rows("catalog.tsv") if row["sample_signs"].startswith("random_")]
assert len(pilot)==6 and len(random)==8192
points = np.array([[int(r["i"+k]) for k in "xyz"] for r in pilot+random])
windows = {}
for outer in (4,6,8):
    off = stencil(outer)
    windows[outer] = off[(off**2).sum(axis=1)>(outer-2)**2]
records, totals = [], []
for model, steps in (("q",(621,1242)), ("l",(56,111))):
    results = {}
    for key, count in zip(("coarse","fine"),steps,strict=True):
        field = read_case(model+key,count)
        core = means(field,points,stencil(2))
        for r,window in windows.items():
            results[key,r] = core-means(field,points,window)
        del field
    for r in windows:
        coarse,fine = (results[key,r] for key in ("coarse","fine"))
        a,b = coarse[6:],fine[6:]
        assert np.isfinite(coarse).all() and np.isfinite(fine).all() and np.linalg.norm(b)>0
        totals.append(dict(model=model, outer_cells=r, rms_change_over_fine=np.linalg.norm(b-a)/np.linalg.norm(b),
                           same_sign=np.mean(a*b>0),correlation=np.corrcoef(a,b)[0,1]))
        for j,site in enumerate(pilot):
            records.append(dict(model=model,outer_cells=r,site=site["sample_signs"],coarse=coarse[j],fine=fine[j],
                                coarse_fraction_le_random=np.mean(a<=coarse[j]),fine_fraction_le_random=np.mean(b<=fine[j])))
save("time_steps.csv",records)
save("random.csv",totals)
replot()
