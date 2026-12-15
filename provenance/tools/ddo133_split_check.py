"""Quantify only the effect of restoring halo gravity to density fluctuations."""
from pathlib import Path
import sys
import numpy as np
from ddo133_trdiff import run,read,write_csv

new,old,out=map(Path,sys.argv[1:])
run(new,out)
split=read(new/"split.csv")
assert len(split)==18 and max(float(r["peak_difference"]) for r in split)<1.e-10
a,b=[read(p/"rings.csv") for p in (new,old)]
assert len(a)==len(b)==108
rows=[]
for i in range(0,108,6):
    keys="mesh pad step nphi myr".split()
    for l,r in zip(a[i:i+6],b[i:i+6]):
        assert all(l[k]==r[k] for k in keys+["ring"])
    def vec(table,name):
        return np.array([complex(float(t[name+"_real"]),float(t[name+"_imag"])) for t in table[i:i+6]])
    np.testing.assert_allclose(vec(a,"q"),vec(b,"q"),rtol=0,atol=1.e-12)
    shift=np.linalg.norm(vec(a,"d")-vec(b,"d"))
    gap=np.linalg.norm(vec(a,"q")-vec(a,"d"))
    rows.append(dict(**{k:a[i][k] for k in keys},dc14_change=shift,new_gap=gap,fraction=shift/gap))
assert max(t["fraction"] for t in rows)>1.e-6
write_csv(out/"correction.csv",rows)
