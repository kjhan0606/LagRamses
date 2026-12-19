"""Compare the same physical volumes in L13, L14 and half-step pilot snapshots."""
from pathlib import Path
import json
import numpy as np
from peak_density_resolution import seed13
from peak_density_growth import snapshot, analyse
from peak_seed_force_audit import read
from peak_paired_shells import measure, radii, dx
from peak_eint_gate import reject_negative_internal_energy

early=.01007596192292711
later=.0116998777905789
seed={13:{m:seed13(m) for m in "ql"},
      14:{m:read(m,root="seed").astype(float) for m in "ql"}}
pilot=json.loads(Path("pilot.json").read_text())["rows"]
calibrated=json.loads(Path("calibrated.json").read_text())["l_PP"]["radii"]

def run(level,suffix,step):
    data={m+"_ic":d for m,d in seed[level].items()}
    end={}
    for m in ("qn" if suffix=="half" else "qnl"):
        label=m+str(level)+suffix
        directory=Path(label)
        logs=[(directory/f"rank_{i}.log").read_text() for i in range(8 if m=="l" else 16)]
        reject_negative_internal_energy(logs)
        number=2 if label=="q14long" else 1
        a,x=snapshot(m,number,step,level,directory)
        np.testing.assert_allclose(a,later if step==160 else early,rtol=1e-10,atol=0)
        end[m]=data[m]=x
    if level==14 and step==8:
        for count,row in analyse(seed[level],end).items():
            for mode in ("centered","detrended"):
                for m in ("q","l","n","q_minus_n"):
                    for k,value in row[mode][m].items():
                        np.testing.assert_allclose(value,pilot[str(count)][mode][m][k],rtol=1.e-9,atol=1.e-15)
    rows={}
    for radius in radii:
        r=radius//(2**(14-level))
        # Hold the physical subcell spacing fixed when the grid changes.
        order=32 if level==13 else 16
        low,high=[measure(data,r,t) for t in (order,order*2)]
        d=high["gravity_difference"]
        np.testing.assert_allclose(d,high["q"]["change"]-high["n"]["change"],atol=1.e-19,rtol=1.e-10)
        rows[radius]=dict(kpc_h=radius*dx,fine=high,coarse=low,
                          delta_over_seed=d/high["q_ic"]["excess"],
                          quadrature_shift=d-low["gravity_difference"])
    return dict(step=step,level=level,aexp=a,rows=rows)

runs={key:run(*args) for key,args in (
    ("early13",(13,"",8)),("early14",(14,"",8)),("half13",(13,"half",16)),
    ("late13",(13,"long",160)),("late14",(14,"long",160)))}
summary=[]
for r in radii:
    items={k:v["rows"][r] for k,v in runs.items()}
    d={k:v["fine"]["gravity_difference"] for k,v in items.items()}
    change={k:v["fine"]["l"]["change"] for k,v in items.items() if "l" in v["fine"]}
    cal=calibrated[str(r)]["fine"]
    summary.append(dict(kpc_h=r*dx,signal=d,delta_lcdm=change,
        spatial_shift_early=d["early13"]/d["early14"]-1,
        spatial_shift_late=d["late13"]/d["late14"]-1,
        time_shift=d["early13"]/d["half13"]-1,
        largest_fractional_quadrature_shift=max(abs(v["quadrature_shift"]/d[k]) for k,v in items.items()),
        calibrated_over_pilot=(cal["gravity_difference"]/cal["q_ic"]["excess"])/items["early14"]["delta_over_seed"],
        same_sign=all(np.sign(v)==np.sign(cal["gravity_difference"]) for v in d.values())))
print(json.dumps(dict(summary=summary,runs=runs),indent=2,allow_nan=False))
