"""Report slopes separately on four fixed rings, independent of the primary pair selection."""
import sys
import numpy as np

sys.path.insert(0, ".")
from baseline import (host, checks, projected, angles, models, curves, rings, index, rms, meshes,
                      scores, table, usable, write, forces, pairs)

ia, ib = np.searchsorted(rings, [[7.75, 7.75, 8.25], [9.75, 10.25, 10.25]])
np.testing.assert_array_equal(rings[ia], [7.75, 7.75, 8.25])
np.testing.assert_array_equal(rings[ib], [9.75, 10.25, 10.25])
fixed = np.unique(np.r_[ia, ib])
ell = np.log10(rings[ib]/rings[ia])
eligible = bool(usable[fixed].all())
forces_ok = all(t["inward"] and max(t["resolution"], t["volume"]) < .05 for k,t in enumerate(checks) if k in fixed)
match = sum((i, j) in pairs for i, j in zip(ia, ib))
assert 0 <= match <= 3
records, vectors, coverage = [], [], []


def compare(tags, speeds):
    assert (speeds[:, fixed] > 0).all()
    d = 2*np.log10(speeds[:, ib]/speeds[:, ia])-ell
    slope = d@ell/(ell@ell)
    residual = d-slope[:, None]*ell
    np.testing.assert_allclose(residual@ell, 0., atol=1.e-13)
    labels = ["total", "Q", "gas"][:len(d)]
    for name, value, beta in zip(labels, d, slope):
        vectors.append(dict(**tags, source=name, first=value[0], second=value[1], third=value[2], slope=beta))
    row = dict(**tags, slope_total=slope[0], slope_Q=slope[1], slope_gas=slope[2] if len(d)==3 else "",
               gap=rms(d[0]-d[1]), residual=rms(residual[0]-residual[1]))
    row["residual_fraction"] = (row["residual"]/row["gap"])**2 if row["gap"] else ""
    np.testing.assert_allclose(row["gap"]**2, row["residual"]**2+(slope[1]-slope[0])**2*rms(ell)**2,
                               atol=1.e-14, rtol=1.e-12)
    for i, label in enumerate(labels[:2]):
        row["gas_"+label] = rms(d[2]-d[i]) if len(d)==3 else ""
        row["gas_residual_"+label] = rms(residual[2]-residual[i]) if len(d)==3 else ""
    records.append(row)


for k, (n, box) in enumerate(meshes):
    tags = dict(host=host, n=n, box=box, angle=-1, beam=0, regular="", eligible=int(eligible),
                force_ok=int(forces_ok), matched=match)
    compare(tags, curves[k][:, index])
    for angle in angles:
        for beam in (1, 2):
            info, covered, data = projected[angle, beam]
            pred = models[angle, beam]
            support = covered[fixed].all()
            pos = (data[fixed] > 0.).all() and (pred[:, :, fixed] > 0.).all()
            if k == 0:
                coverage.append(dict(host=host, angle=angle, beam=beam, regular=info["regular"],
                                     eligible=int(eligible), coverage=int(support), positive=int(pos),
                                     valid=int(eligible and support and pos)))
            if eligible and support and pos:
                view = dict(tags, angle=angle, beam=beam, regular=info["regular"])
                compare(view, np.vstack([pred[k], data]))
assert len(coverage) == len(scores) == 16
assert len(records) == 3*(1+sum(t["valid"] for t in coverage))
write("fixed", records)
write("vectors", vectors)
write("support", coverage)
print("FIRE_MHD_FIELD_VERIFIED")
