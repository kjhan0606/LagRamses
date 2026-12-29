"""Append a matched LCDM output to previously verified QUMOND environmental measurements."""
import csv
from pathlib import Path
import sys

import numpy as np

import g451_env as env
from zoom_paired_ages import read_info


def read_table(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for key in row.keys()-{"stage","model","source","site"}:
            row[key] = float(row[key])
    return rows


def match(stage):
    root = Path(Path("latest.txt").read_text().strip())
    meta = read_info(root.with_name("info_"+root.stem[-5:]+".txt"))
    state = env.read(root.parents[1]/"summary.json")
    assert state["step"]==meta["nstep_coarse"]
    # Independent checks on the epoch and physical cell width use the Q
    # output registered before the LCDM continuation.
    q = env.read("expansion.json")["epochs"][stage]["q"]
    np.testing.assert_allclose(meta["aexp"],q["aexp"],rtol=1.e-11,atol=0)
    a = meta["aexp"]
    H = meta["H0"]*np.sqrt(meta["omega_m"]/a**3+meta["omega_k"]/a**2+meta["omega_l"])/1000
    ref = dict(step=state["step"], aexp=q["aexp"], cell_kpc=q["cell_kpc"], H_kms_kpc=H)
    prior = read_table("old.csv")
    assert len(prior)==210
    centres = {k:np.array(v) for k,v in env.read("archive.json")["centres"].items()}
    assert set(centres)=={"434","451","470","487","503","1059","q_parent"}
    qrows = [r for r in prior if r["stage"]==stage and r["model"]=="q"]
    assert len(qrows)==21
    for r in qrows:
        np.testing.assert_allclose([r["z"],r["aperture_kpc"]],[1/a-1,4*q["cell_kpc"]],rtol=1.e-10)
    rows, checks = [], []
    env.sample(stage,"l",root,centres,env.kernels(),{"epochs":{stage:{"l":ref}}},rows,checks,new_lcdm=True)
    assert len(rows)==42 and len(checks)==6
    prev = [r for r in prior if r["stage"]==stage and r["model"]=="l"]
    if stage=="extend":
        assert len(prev)==42
        for r,old in zip(rows,prev,strict=True):
            for key,val in r.items():
                if isinstance(val,str):
                    assert val==old[key]
                else:
                    np.testing.assert_allclose(val,old[key],rtol=1.e-10,atol=1.e-13)
    else:
        assert stage=="step621" and not prev
    combined = rows+qrows
    paired = env.compare(combined,centres,(stage,))
    assert len(paired)==21
    env.write("fields.csv",combined)
    env.write("paired.csv",paired)
    env.write("checks.csv",checks)
    print(stage,meta["aexp"],state["step"],len(paired),flush=True)


if __name__=="__main__":
    match(sys.argv[1])
