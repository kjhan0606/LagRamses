"""Solve on two meshes and audit all seven eligible galaxies before any velocity comparison."""
import csv
import os
import sys

import numpy as np

sys.path.insert(0,".")
import dense
from transfer import image, read, GRID


def main():
    eligible = [r for r in read("rings") if int(r["qflag"])==0 and r["noninward_qumond_at"]=="none"]
    assert len(eligible)==7 and len({r["name"] for r in eligible})==7
    chosen = {r["name"]:r for r in read("summary") if r["strength"]==r["chosen"] and float(r["qflag"])==0}
    assert set(chosen)=={r["name"] for r in eligible}
    fields = read("fields")
    original = read("pilot")
    bank = {}
    rows = []
    for i,entry in enumerate(eligible):
        name = entry["name"]
        scores, _, (src,stars,gas,_) = image(entry)
        n = int(entry["rings"])
        sel = chosen[name]
        strength = float(sel["chosen"])
        assert int(sel["training_count"])==6 and scores[GRID.index(strength)]["supported"]
        np.testing.assert_allclose(scores[GRID.index(strength)]["rms"],float(sel["rms"]),rtol=1.e-8)
        ring = np.arange(n)*64+31
        for prior in dense.PRIORS:
            previous = [p for p in fields if p["name"]==name and p["prior"]==prior and float(p["strength"])==strength]
            assert len(previous)==n
            ref = np.array([[float(p[k]) for k in ("g_baryon_m_s2","g_qumond_m_s2")] for p in previous]).T
            for mesh,case in zip(("base","fine"),dense.CASES[:2],strict=True):
                profile = dense.solve(stars,gas[strength],src,prior,case,int(os.environ["SLURM_CPUS_PER_TASK"]))
                x,b,q = np.array([[p[k] for k in ("radius_beams","g_baryon_m_s2","g_qumond_m_s2")]
                                   for p in profile]).T
                np.testing.assert_array_equal(x,np.arange(1,641)/64)
                assert np.isfinite([b,q]).all()
                if mesh=="base":
                    np.testing.assert_allclose([b[ring],q[ring]],ref,rtol=1.e-8,atol=1.e-20)
                if name=="WALLABY J124433-021916" and mesh=="fine":
                    old = [r for r in original if r["prior"]==prior and r["mesh"]=="fine"]
                    np.testing.assert_allclose([b[:320],q[:320]],
                        np.array([[float(r["gbar"]),float(r["gQ"])] for r in old]).T,rtol=1.e-8,atol=1.e-20)
                bank[f"{i}_{prior}_{mesh}"]=np.array([b,q])
                print(name,prior,mesh,flush=True)
            rows.append(dict(index=i,name=name,batch=entry["batch"],rings=n,prior=prior,strength=strength,
                             min_q=q[ring].min(),min_b=b[ring].min(),
                             max_q_shift=np.max(abs(q[ring]-ref[1])/abs(ref[1]))))
    with open("selection.csv","x") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    np.savez_compressed("force.npz",radius=x,**bank)
    print("SEVEN_FIELDS_VERIFIED")


if __name__=="__main__":
    main()
