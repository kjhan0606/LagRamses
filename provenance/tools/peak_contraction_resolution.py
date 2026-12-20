"""Sensitivity of the fitted gas contraction to pilot mesh and step choices."""
import json
from pathlib import Path
import numpy as np
from peak_shell_contraction import control, fit, dx, radii, geometry, snapshot, reject_negative_internal_energy

ref = json.loads(Path("shells.json").read_text())["runs"]


def measure(key, level, suffix, step):
    coarse = 2**(14-level)
    directory = lambda m: Path(m+str(level)+suffix)
    fields = {}
    for m in ("qn" if suffix=="half" else "qnl"):
        root = directory(m)
        reject_negative_internal_energy((root/f"rank_{i}.log").read_text()
                                        for i in range(8 if m=="l" else 16))
        number = 2 if root.name=="q14long" else 1
        a,d,v = snapshot(m,number,step,level,root,velocity=True)
        np.testing.assert_allclose(a,ref[key]["aexp"],rtol=1.e-10,atol=0)
        fields[m] = d,v
    fields["q_minus_n"] = tuple(x-y for x,y in zip(fields["q"],fields["n"]))
    out = {}
    for r in radii:
        n = r//coarse
        inner,_,shell,direction,dist = geometry(n,16*coarse)
        idx = shell>0
        pos = direction[:,idx]*dist[idx]*dx*coarse
        mid = 64//coarse
        cut = (slice(mid-2*n,mid+2*n),)*3
        row = out[r] = {}
        for m,(d,v) in fields.items():
            row[m] = fit(pos,v[(slice(None),*cut)][:,idx]*1000,shell[idx])
            row[m]["excess"] = np.sum(d[cut]*(inner-shell))
            old = ref[key]["rows"][str(r)]["coarse"]
            value = old["gravity_difference"] if m=="q_minus_n" else old[m]["excess"]
            np.testing.assert_allclose(row[m]["excess"],value,rtol=1.e-9,atol=1.e-16)
        np.testing.assert_allclose(row["q"]["contraction"]-row["n"]["contraction"],
                                   row["q_minus_n"]["contraction"],rtol=1.e-9,atol=1.e-13)
    for r in radii[:-1]:
        for m,f in out[r].items():
            f["inner_minus_outer"] = f["contraction"]-out[2*r][m]["contraction"]
    return out


control()
runs = {k:measure(k,*args) for k,args in (
    ("early13",(13,"",8)),("early14",(14,"",8)),("half13",(13,"half",16)),
    ("late13",(13,"long",160)),("late14",(14,"long",160)))}
rows = []
for name, first, second in (("early spatial","early13","early14"),
                             ("late spatial","late13","late14"),("early temporal","early13","half13")):
    for r in radii:
        u,v = [runs[k][r]["q_minus_n"] for k in (first,second)]
        row = dict(test=name,r_ckpc_h=dx*r,base=u["contraction"],fine=v["contraction"],
                   shift=u["contraction"]/v["contraction"]-1)
        if r<32:
            row.update(base_slope=u["inner_minus_outer"],fine_slope=v["inner_minus_outer"])
        rows.append(row)
print(json.dumps(dict(comparisons=rows,runs=runs),indent=2,allow_nan=False))
