"""Velocity response at fixed comoving sites before and after the first eight zoom steps."""
import json
import sys
from pathlib import Path

import numpy as np
from peak_zoom_strain import A, DX, gradient, read, split


def field(branch, level, late, a):
    restart = late and branch == "q" and level == 14
    report = json.loads(Path(f"{branch}{level}/summary.json").read_text())
    step = 160 if late else 8
    assert report["checkpoint_step"] == step
    epoch = report["aexp"] if restart else report["aexp"][step-1]
    np.testing.assert_allclose(epoch,a,rtol=1e-11,atol=0)
    return read(branch,level,"velocity",expected_epoch=a,dump=2 if restart else 1,step=step)/1000


def compare(first, second):
    def stats(x):
        _, out = split(x)
        out["spatial_fraction"] = float((np.linalg.norm(x-x.mean(2,keepdims=True))/np.linalg.norm(x))**2)
        return out

    def change(x, y):
        ratio = np.linalg.norm(y)/np.linalg.norm(x)
        cosine = np.vdot(x,y)/np.linalg.norm(x)/np.linalg.norm(y)
        factor = np.vdot(x,y)/np.vdot(x,x)
        error = np.linalg.norm(y-factor*x)/np.linalg.norm(y)
        np.testing.assert_allclose(cosine**2+error**2,1.,rtol=1e-11)
        return dict(ratio=ratio,cosine=cosine,projection=factor,relative_remainder=error)

    return dict(early=stats(first), late=stats(second), full=change(first,second),
                varying=change(first-first.mean(2,keepdims=True),second-second.mean(2,keepdims=True)))


def measure(level):
    epoch = json.loads(Path(f"n{level}/summary.json").read_text())["aexp"][159]
    assert A<epoch<.02
    rows = {}
    late = [field(b,level,True,epoch) for b in "qn"]
    import os
    os.chdir("early")
    early = [field(b,level,False,A) for b in "qn"]
    os.chdir("..")
    for width in (40,80):
        for h in (1,2,4):
            u,v = [gradient(q-n,h,width,DX*a/A) for (q,n),a in ((early,A),(late,epoch))]
            row = compare(u,v)
            row["late_span_pc"] = 2000*h*DX*epoch/A
            row["early_span_pc"] = 2000*h*DX
            row["late_law_over_newton"] = np.linalg.norm(v)/np.linalg.norm(gradient(late[1],h,width,DX*epoch/A))
            rows[f"{width}_{h}"] = row
    return dict(level=level,a=[A,epoch],units="km/s/kpc",rows=rows)


if __name__=="__main__":
    sample = np.arange(90.).reshape(3,3,10)
    check = compare(sample,3*sample)
    for name in ("full","varying"):
        np.testing.assert_allclose(check[name]["ratio"],3)
        assert check[name]["relative_remainder"]<1e-14
    print(json.dumps(measure(int(sys.argv[1])),indent=2,allow_nan=False))
