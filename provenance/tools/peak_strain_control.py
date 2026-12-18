"""Compare the gravity-law contrast with changes induced by mesh and particle resolution."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from peak_strain_seed import A, DX, gradient, initial, project, read


def norm(x):
    return np.linalg.norm(x)


def metrics(s, g, t):
    rest = t-s
    other = rest-g
    coefficients = [np.vdot(x,t)/norm(t)**2 for x in (s,g,other)]
    np.testing.assert_allclose(sum(coefficients),1.,rtol=0,atol=1e-12)
    return [norm(g)/norm(t),norm(g)/norm(rest),*coefficients,np.vdot(g,rest)/(norm(g)*norm(rest))]


def main():
    v = np.arange(30.).reshape(3,10)
    np.testing.assert_allclose(metrics(2*v,-v,4*v),[.25,.5,.5,-.25,.75,-1])
    reference = {}
    with open("seed.csv") as stream:
        for row in csv.DictReader(stream):
            reference[int(row["level"]),int(row["width"]),float(row["span_pc"]),row["component"]] = row
    fields = {}
    for level in (13,14):
        q,n = [json.loads(Path(f"{key}{level}/summary.json").read_text()) for key in "qn"]
        assert q["checkpoint_step"] == n["checkpoint_step"] == 8
        np.testing.assert_allclose(q["aexp"][:8],n["aexp"][:8],rtol=1e-12,atol=0)
        np.testing.assert_allclose(q["aexp"][7],A,rtol=1e-12,atol=0)
        seed = (initial("q",level)-initial("l",level))*(.01/A)
        q,n,l = [read(key,level,"velocity") for key in "qnl"]
        fields[level] = (seed,(q-n)/1000,(q-l)/1000)
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("width,span_pc,component,law_over_total,law_over_remainder,seed_projection,"
                     "law_projection,other_projection,law_remainder_cosine,law_shift_over_law,"
                     "total_shift_over_law,remainder_shift_over_law").split(","))
    for width in (40,80):
        for h in (1,2,4):
            levels = [[gradient(x,h,width,DX) for x in fields[level]] for level in (13,14)]
            span = round(2000*h*DX,2)
            for label in ("full","residual"):
                if label == "residual":
                    levels = [[x-x.mean(axis=2,keepdims=True) for x in group] for group in levels]
                for level,(s,g,t) in zip((13,14),levels,strict=True):
                    row = reference[level,width,span,label]
                    np.testing.assert_allclose(project(s,t),[float(row[key]) for key in
                        ("seed_ratio","signed_projection","remainder_ratio","cosine","rms_kms_kpc")],rtol=1e-11,atol=0)
                ds,dg,dt = [x-y for x,y in zip(*levels,strict=True)]
                errors = [norm(x)/norm(g) for x in (dg,dt,dt-ds)]
                writer.writerow([width,span,label,*metrics(s,g,t),*errors])


if __name__ == "__main__":
    main()
