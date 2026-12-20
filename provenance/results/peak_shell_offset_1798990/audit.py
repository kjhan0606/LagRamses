"""Paired centre shifts in shell contraction. Apply identical offsets to both shells."""
from pathlib import Path
import json
import numpy as np


def read(name):
    return json.loads(Path(name).read_text())


def analyse(epoch, site):
    data = read(f"{epoch}_{site}.json")
    assert data["site"]==site and data["step"]==epoch
    fields = {(tuple(row["shift"]),row["radius_cells"],row["order"]):row["fields"]
              for row in data["rows"]}
    zero = (0,0,0)
    offsets = [tuple(map(int,i*k)) for i in np.eye(3,dtype=int) for k in (-1,1)]
    assert len(fields)==len(data["rows"])==26
    rows = []
    for r in [4,8,16]:
        def pair(off=zero,order=16,method="volume"):
            inner = fields[off,r,order]
            outer = fields[off,2*r,order]
            c = lambda layer,model: layer[model][method]["contraction"]
            contrast = c(inner,"q_minus_n")-c(outer,"q_minus_n")
            if method=="volume":
                independent = (c(inner,"q")-c(outer,"q"))-(c(inner,"n")-c(outer,"n"))
                np.testing.assert_allclose(independent,contrast,rtol=1.e-9,atol=1.e-13)
            assert contrast==inner["q_minus_n"][method]["inner_minus_outer"]
            return contrast
        baseline = pair()
        x = fields[zero,r,16]
        growth = x["l"]["volume"]["inner_minus_outer"]-x["l_ic"]["volume"]["inner_minus_outer"]
        row = dict(r_ckpc_h=r*100000/16384,inner_minus_outer=baseline,
                   quadrature_shift=pair(order=8)-baseline,
                   initial_mass_weight_shift=pair(method="mass")-baseline,
                   lcdm_growth_in_inner_minus_outer=growth)
        if r<16:
            values = np.array([pair(off) for off in offsets])
            row.update(min_shifted=values.min(),max_shifted=values.max(),
                       max_absolute_shift=max(abs(values-baseline)),
                       same_sign=bool(np.all(values*baseline>0)))
        rows.append(row)
    return dict(centre=data["centre"],aexp=data["aexp"],rows=rows)


pilot = read("pilot.json")["comparisons"]
checks = []
for p in pilot:
    if "fine_slope" not in p:
        continue
    checks.append(dict(test=p["test"],r_ckpc_h=p["r_ckpc_h"],
                       overall_shift_pct=100*p["shift"],
                       paired_shift_pct=100*(p["base_slope"]/p["fine_slope"]-1)))
print(json.dumps(dict(pilot=checks, zooms={site:[analyse(int(k),site)
                 for k in Path("epochs.txt").read_text().split()] for site in ("l_PP","q_PP")}),
                 indent=2,allow_nan=False))
