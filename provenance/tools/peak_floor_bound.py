"""Bound the upward correction possible with nonnegative pre-cooling energies."""
import csv
import json
from pathlib import Path
import re
import numpy as np

out = {}
with open("steps.csv","x") as stream:
    writer = csv.writer(stream,lineterminator="\n")
    writer.writerow("case step a delta_code max_positive_input_code ratio lower_deficit_code".split())
    for label in ("l","lfine","ltight"):
        root = Path(label)
        if not root.exists():
            continue
        meta = json.loads((root/"summary.json").read_text())
        cfg = (root/"effective.nml").read_text().split()
        for item in ("T2_star=0.","jeans_ncells=0.","cooling_method='original'","neq_chem=.false.",
                     "smallr=1d-10","gamma=1.6666666666666667","levelmin=8","levelmax=8",
                     "dust_mass_enabled=.false.","isothermal=.false.","delayed_cooling=.false."):
            assert item in cfg
        log = (root/"rank_0.log").read_text()
        calls = re.findall(r"\[RAR_COOLING_LEVEL\] (.*)",log)
        state = [x.split()[:33] for x in log.split("RAR_GLOBAL_INVENTORY_V1before_cooling")[1:]]
        assert len(calls)==len(state)==meta["steps"]
        ratios, excess, floors = [], [], []
        for i,(line,gas) in enumerate(zip(calls,state,strict=True)):
            row = {k:float(v) for k,v in re.findall(r"(\w+)=\s*(\S+)",line)}
            a = row["aexp"]
            assert i==row["step"]==int(gas[0]) and row["nonfinite_cells"]==0 and row["leaf_updates"]==256**3
            np.testing.assert_allclose([a,float(gas[3])],[float(gas[1]),meta["gas_mass"]],rtol=1e-10)
            correction = row["committed_energy_code"]-row["heating_rhs_code"]+row["cooling_rhs_code"]
            velocity = 1e7*meta["saved"]["boxlen_ini"]/a
            # Conditional on nonnegative densities, max(rho,smallr) <= rho+smallr.
            bound = (float(gas[3])+1e-10)*.01*1.3806200e-16/(1.6600000e-24*velocity**2*(2/3))
            ratio = correction/bound
            assert np.isfinite(ratio)
            # Leave one percent of the bound as a numerical margin, not a roundoff theorem.
            lower = max(0.,correction-1.01*bound)
            ratios.append(ratio)
            excess.append(lower)
            floors.append(bound)
            writer.writerow([label,i,a,correction,bound,ratio,lower])
        scale = (1e2*meta["saved"]["boxlen_ini"]/meta["aexp"])**2/meta["gas_mass"]
        out[label] = dict(steps=len(calls),above_bound_with_margin=sum(x>0 for x in excess),
                          first_step=next((i for i,x in enumerate(excess) if x>0),None),
                          peak_ratio=max(ratios),sum_bound_km2_s2=sum(floors)*scale,
                          excess_km2_s2=sum(excess)*scale)
print(json.dumps(out,indent=2,allow_nan=False))
