"""Separate fixed-initial-field gas response from time-step and window effects."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt

from g434_angular import analyze, check, moments, snapshot
from g434_matched_thermal import measure, refmap

check()
marker, _ = refmap(Path("mask"))
mask = marker.astype(bool)
assert mask.sum() == 15116 and np.ptp(np.argwhere(mask), axis=0).max() < 128
# Fix a centre using only initial geometry. Ties use lexicographic order.
edge = distance_transform_edt(mask)
centre = np.array(np.unravel_index(edge.argmax(), mask.shape))
radius = int(np.ceil(edge.max()))-1
assert radius >= 2
del edge
radii = {"inner": radius//2, "outer": radius}
counts = {}
for name, r in radii.items():
    offsets = np.indices((2*r+1,)*3).reshape(3,-1).T-r
    cells = centre + offsets[np.sum(offsets**2,axis=1) <= r**2]
    assert mask[tuple(cells.T)].all()
    counts[name] = len(cells)
counts["mask"] = int(mask.sum())


def evaluate(path, stats):
    totals = {name:np.zeros((7,7)) for name in counts}
    volumes = {name:np.zeros((7,7)) for name in counts}

    def accumulate(base, pos, mass, vel, dv):
        rr = np.sum((base-centre)**2,axis=1)
        for name in counts:
            take = slice(None) if name=="mask" else rr <= radii[name]**2
            x, v, m = pos[take], vel[take], mass[take]
            if m.size:
                totals[name][:] += moments(m,x,v)
                volumes[name][:] += moments(np.full(m.size,dv),x,v)

    full = snapshot(path,mask,stats,collect=accumulate)
    report = {}
    for name in counts:
        np.testing.assert_allclose(volumes[name][0,0], counts[name]/mask.size, rtol=1e-13,atol=0)
        gas = analyze(totals[name])
        space = analyze(volumes[name])
        if name == "mask":
            np.testing.assert_allclose(gas["j"], full["j"], atol=1e-12, rtol=1e-10)
        report[name] = dict(gas=gas, volume=space)
    return report


epoch = sys.argv[1]
a, models = {"24": (.01046884562391525, "QNT"), "72": (.011511148041795, "QNL"),
             "195": (.015019007540725, "QNL")}[epoch]
results = {}
for model, file in zip(models,sys.argv[2:],strict=True):
    path = Path(file)
    if model in "QL" and epoch!="24":
        ref = json.loads(Path("thermal.json").read_text())
        stats = ref["LCDM" if model=="L" else "QUMOND"]
    else:
        stats = measure(path, marker)
    np.testing.assert_allclose(stats["aexp"], a, rtol=1e-10,atol=0)
    if model!="L":
        np.testing.assert_allclose(stats["omega_m"], stats["omega_b"], rtol=1e-6,atol=0)
    else:
        assert stats["omega_m"] > 2*stats["omega_b"]
    results[model] = evaluate(path,stats)
    if epoch!="24" and model in "QL":
        archived = json.loads(Path("angular.json").read_text())["LCDM" if model=="L" else "QUMOND"]
        np.testing.assert_allclose(results[model]["mask"]["gas"]["j"], archived[1 if epoch=="72" else 2]["j"],
                                   rtol=1e-9,atol=1e-11)
    print("verified",model, file, file=sys.stderr,flush=True)
changes = {}
for name in counts:
    def vector(model, weight="gas"):
        return np.array(results[model][name][weight]["j"])
    norm = np.linalg.norm
    q, n, other = map(vector,models)
    changes[name] = dict(q=norm(q), n=norm(n), ratio=norm(q)/norm(n), difference=norm(q-n),
                         direction_cosine=q@n/(norm(q)*norm(n)), other=norm(other),
                         other_difference_over_qn=norm(q-other)/norm(q-n),
                         q_weight_change=norm(q-vector("Q","volume"))/norm(q),
                         n_weight_change=norm(n-vector("N","volume"))/norm(n))
print(json.dumps(dict(epoch=epoch,aexp=a,centre=centre.tolist(),radii=radii,counts=counts,
                      changes=changes,details=results),indent=2,allow_nan=False))
