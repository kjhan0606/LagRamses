"""Split the endpoint thermal change into recorded source and remaining updates."""
import json
import re
from pathlib import Path

import numpy as np
from peak_oct_energy import energy


def audit(label):
    text = (Path(label)/"rank_0.log").read_text()
    data = energy(label)
    n = data["steps"]
    matches = re.findall(r"\[RAR_COOLING_LEVEL\] (.*)",text)
    rows = [dict(re.findall(r"(\w+)=\s*(\S+)",line)) for line in matches]
    assert len(rows)==n
    def column(name):
        x = np.array([float(row[name]) for row in rows])
        assert np.isfinite(x).all()
        return x
    np.testing.assert_array_equal(column("step"),np.arange(n))
    assert np.all(column("level")==8) and np.all(column("leaf_updates")==256**3)
    assert not np.any(column("nonfinite_cells"))
    def gas(phase):
        arr = np.array([s.split()[:33] for s in text.split("RAR_GLOBAL_INVENTORY_V1"+phase+"_cooling")[1:]],float)
        np.testing.assert_array_equal(arr[:,0],np.arange(n))
        np.testing.assert_allclose(arr[:,1],column("aexp"),rtol=1e-12)
        return arr[:,7]
    rhs = column("heating_rhs_code")-column("cooling_rhs_code")
    actual = column("committed_energy_code")
    end = gas("after")
    delta = end-gas("before")
    np.testing.assert_allclose(delta,actual,rtol=0,atol=1e-11*max(end))
    # Compare in code energies converted once at the final epoch. This
    # is an additive ledger, not the time integral of physical luminosity.
    e = data["energy_km2_s2"]
    scale = e["total"]/end[-1]
    data.update(rhs=rhs.sum()*scale, applied=actual.sum()*scale, extra=(actual-rhs).sum()*scale,
                remaining=e["thermal"]-actual.sum()*scale, opposite_steps=int(sum(actual*rhs<0)),
                max_inventory_discrepancy=max(abs(delta-actual))*scale)
    return data


out = {}
prev = None
for label in ("l","lfine","ltight"):
    if not Path(label).exists():
        continue
    row = out[label] = audit(label)
    if prev:
        assert row["steps"]>prev["steps"]
        diff = {k:row[k]-prev[k] for k in ("rhs","extra","remaining")}
        diff["thermal"] = row["energy_km2_s2"]["thermal"]-prev["energy_km2_s2"]["thermal"]
        np.testing.assert_allclose(sum(diff[k] for k in ("rhs","extra","remaining")),diff["thermal"],atol=1e-12)
        row["change_from_previous"] = diff
    prev = row
print(json.dumps(out,indent=2,allow_nan=False))
