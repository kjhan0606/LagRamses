"""Check transport in the first four updates. No endpoint certification."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
from g434_qwork import parse
from track import state, thermal

steps = range(276, 280)
prior = json.loads(Path("minmod.json").read_text())
with open("other.csv") as f:
    other = list(csv.DictReader(f))
with open("response.csv") as f:
    first, = [r for r in csv.DictReader(f) if r["method"]=="HLLC1" and float(r["dt"])==.085]
stages, cells = {}, {}
for line in Path("records.txt").read_text().splitlines():
    rank, text = line.split(maxsplit=1)
    owner = int(rank)+1
    if text.startswith("G434_QWORK_V1"):
        r = parse(text)
        key = r["step"],r["level"],owner
        assert key not in stages and owner==r["rank"] and not any(r["bad"])
        assert abs(r["dt"]-.085)<1.e-12 and r["level"] in range(8,13)
        stages[key] = r
    else:
        w = text.split()
        i, lev, who, x, y, z = map(int,w[1:7])
        assert (lev, who, x, y, z) == (12,owner,1920,2036,1914)
        assert i not in cells and w[0]=="G434_TRACK_V1" and len(w)==18
        f = np.array(w[7:],float)
        assert np.isfinite(f).all()
        cells[i] = (owner,f[0],f[1:6],f[6:])
assert sorted(cells) == list(steps)
output = []
for i, (_, _, leaves, _) in zip(steps,prior["regrids"],strict=True):
    owner, stage_a, u, v = cells[i]
    stage = [r for (j,_,_),r in stages.items() if i==j]
    assert {r["rank"] for r in stage}==set(range(1,17))
    assert sum(r["leaves"] for r in stage)==leaves
    ref, = [r for r in other if r["method"]=="HLLC2" and int(r["step"])==i]
    a = float(ref["start_a"])
    # The clock used inside transport has already advanced by one interval.
    next_a = float(other[i-275]["start_a"]) if i<279 else prior["final_scale_factor"]
    np.testing.assert_allclose(stage_a,next_a,atol=0,rtol=1.e-10)
    init = state(u,a)
    assert thermal(v)>0
    trough = stages[i,12,owner]
    assert thermal(v)>=trough["internal"][1]*(1-1.e-10)
    if i==276:
        np.testing.assert_allclose(thermal(v),float(first["target_internal"]),rtol=1.e-9,atol=0)
        np.testing.assert_allclose([thermal(u),u[0]],[float(ref[k]) for k in
                                   ("transport_energy_before","density")],rtol=1.e-10,atol=0)
    output.append(dict(step=i,leaves=int(leaves),start_a=a,transport_a=stage_a,
                       density=u[0],T_over_mu_K=init["T_over_mu_K"],
                       thermal_before=thermal(u),thermal_after=thermal(v),
                       entropy_proxy_ratio=thermal(v)/thermal(u)*(u[0]/v[0])**(5/3),
                       global_min_after=min(r["internal"][1] for r in stage),
                       global_min_kick=min(r["post_min"] for r in stage),
                       density_shift=u[0]/float(ref["density"])-1,
                       is_rank_minimum=int(np.array_equal(v,trough["transported"]))))
with open("cell.csv","x") as f:
    w = csv.DictWriter(f,fieldnames=list(output[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(output)
