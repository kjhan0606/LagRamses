"""Quantify numerical structure in initially uniform periodic gas."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from check_qumond_cosmo_step import record, read_epoch, records


def cases():
    for model in ("constant","qconstant","weak","qweak"):
        for steps in (32,64):
            yield model,steps
    for model in ("static","qstatic"):
        yield model,32


if sys.argv[1]=="prepare":
    for model,steps in cases():
        case = model.replace("static","constant")
        d = Path(f"{model}_{steps}")
        d.mkdir()
        nml = Path(case,"effective.nml").read_text().replace("nstepmax=1",f"nstepmax={steps}")
        (d/"effective.nml").write_text(nml)
        for level in (3,4,5):
            n = 2**level
            for src in Path(case,f"ic{level}").glob("ic_*"):
                dest = d/src.parent.name/src.name
                dest.parent.mkdir(exist_ok=True)
                if model.endswith("static") and src.name=="ic_velbx":
                    dest.write_bytes(src.read_bytes()[:56]+record(bytes(4*n*n))*n)
                else:
                    dest.symlink_to(src.resolve())
    sys.exit()

rows, results, final = [],{},{}
for model,steps in cases():
    d = Path(f"{model}_{steps}")
    log = (d/"run.log").read_text()
    assert "Run completed" in log and "IC/namelist omega_b consistent" in log
    assert len(records(log,"RAR_QUMOND_EVOLVE_END_V1",5))==steps
    files = sorted(d.glob("composite_epoch_*_leaf.tsv"))
    assert len(files)==steps+1
    for i,f in enumerate(files):
        a,t,_,x = read_epoch(f)
        if not i:
            start = t
            geom = x[:,:6]
            w = x[:,5]**3
            np.testing.assert_allclose(w.sum(),1.,atol=1e-14,rtol=0)
            m = w@x[:,6]
            if not model.endswith("weak"):
                assert np.ptp(x[:,6])==0 and not x[:,9:13].any()
        np.testing.assert_array_equal(x[:,:6],geom)
        np.testing.assert_allclose(t-start,i*.64/steps,rtol=0,atol=2e-12)
        mass = w@x[:,6]
        assert abs(mass-m)<1e-12
        delta = (x[:,6]-x[0,6])/mass
        delta -= w@delta
        rows.append(dict(run=d.name,step=i,a=a,elapsed=t-start,mass=mass,
                         rms=np.sqrt(w@(delta**2)),span=np.ptp(delta),
                         peak_force=abs(x[:,10:]).max(),peak_phantom=abs(x[:,9]).max()))
    results[d.name] = rows[-1]
    final[d.name] = delta
for steps in (32,64):
    a,b = (final[f"q{model}_{steps}"] for model in ("constant","weak"))
    results[f"comparison_{steps}"] = dict(bulk_over_weak=np.linalg.norm(a*np.sqrt(w))/np.linalg.norm(b*np.sqrt(w)))
with open("history.csv","x") as f:
    writer = csv.DictWriter(f,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
print(json.dumps(results,indent=2,allow_nan=False))
