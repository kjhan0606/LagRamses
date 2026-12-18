"""Compare nested quadrature decisions on identical blinded mock surveys."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp


def main():
    data = np.load("group_logs.npz")
    assert len(data.files) == 5
    total = sum(data[k] for k in data.files)
    assert total.shape == (4, 2, 2, 2, 2, 2, 768)
    mixed = logsumexp(total, axis=-3) - np.log(2)
    margin = mixed[..., 0, :] - mixed[..., 1, :]
    old_mixed = logsumexp(total, axis=-2) - np.log(2)
    old_margin = old_mixed[..., 0, :] - old_mixed[..., 1, :]
    assert margin.shape == (4, 2, 2, 2, 768) and np.all(np.isfinite(margin))
    with Path("scores.csv").open(newline="") as f:
        scores = list(csv.DictReader(f))
    with Path("recovery.csv").open(newline="") as f:
        recovery = list(csv.DictReader(f))
    output = []
    for c, case in enumerate(("original", "straight")):
        for p, prior in enumerate(("constant_sfr_broad", "broad_formed_mass")):
            for b, source in enumerate(("qumond", "nfw")):
                selected = [r for r in scores if r["omitted"] == "none" and r["case"] == case
                            and r["prior"] == prior and r["source"] == source]
                assert len(selected) == 4
                for k, row in enumerate(sorted(selected, key=lambda r: int(r["points"]))):
                    assert int(row["points"]) == (2, 4, 8, 16)[k]
                    assert int(row["choose_q"]) == np.count_nonzero(old_margin[k, c, p, b] > 0)
                output.append(dict(case=case, prior=prior, source=source,
                    changed_4_to_8=int(np.count_nonzero((margin[1,c,p,b]>0)!=(margin[2,c,p,b]>0))),
                    changed_8_to_16=int(np.count_nonzero((margin[2,c,p,b]>0)!=(margin[3,c,p,b]>0))),
                    choose_q_16=int(np.count_nonzero(margin[3,c,p,b]>0)), draws=768))
    ess=np.array([float(r["median_ess"]) for r in recovery])
    cover=np.array([float(r["coverage90"]) for r in recovery])
    assert len(recovery)==48 and np.isfinite(ess).all() and np.isfinite(cover).all()
    report={"scope":"Same conditional mock surveys; no observed velocity data.","results":output,
            "recovery_16": {"min_median_ess":float(ess.min()), "median_median_ess":float(np.median(ess)),
                            "min_coverage90":float(cover.min()),"median_coverage90":float(np.median(cover))},
            "caveat":"Conditional approximations and nuisance priors remain; no observed model selection."}
    Path("comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
