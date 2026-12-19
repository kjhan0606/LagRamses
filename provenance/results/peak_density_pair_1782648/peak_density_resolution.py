"""Compare QUMOND minus baryon-only Newtonian density fields on common blocks."""
from pathlib import Path
import json
import sys

import numpy as np
from peak_density_growth import analyse, snapshot
from peak_seed_force_audit import read
from qumond_peak_zoom_registration import cube


def seed13(branch="q"):
    assert branch in ("q", "l")
    d,h = cube(Path(f"{branch}13/ic13/ic_deltab"))
    np.testing.assert_allclose([h[3], h[7], h[8], h[11]], [100/.6736/8192,.01,.315 if branch=="l" else .0493017,.0493017],rtol=1e-6)
    offset = np.array(h[4:7])/h[3]
    np.testing.assert_allclose(offset,offset.round(),rtol=0,atol=.002)
    start = 4080-offset.round().astype(int)
    assert (start>=0).all() and (start+64<=d.T.shape).all()
    return d.T[tuple(slice(i,i+64) for i in start)].astype(float)


def compare(x,y,count):
    coord = np.indices((count,)*3).reshape(3,-1).T
    basis = np.linalg.qr(np.column_stack((np.ones(len(coord)),coord-coord.mean(0))),mode="reduced")[0]
    def project(v):
        w=len(v)//count
        u=v.reshape(count,w,count,w,count,w).mean((1,3,5)).ravel()
        u-=u.mean()
        return u,u-basis@(basis.T@u)
    norm=np.linalg.norm
    return {name:dict(relative_l2=norm(a-b)/norm(b),cosine=(a@b)/(norm(a)*norm(b)))
            for name,a,b in zip(("centered","detrended"),project(x),project(y))}


if __name__ == "__main__":
    seed={13:seed13(),14:read("q",root="seed").astype(float)}
    ref=json.loads(Path("pilot.json").read_text())["rows"]
    result={}
    for step in ([8,160] if sys.argv[1]=="pilot" else [160]):
        epochs=[]
        delta={}
        row=result[step]={}
        for level in ([13] if step==160 and sys.argv[1]=="pilot" else [13,14]):
            fields={}
            for m in "qn":
                label=f"{m}{level}" if step==8 else f"{m}{level}long"
                dump=2 if label=="q14long" else 1
                a,fields[m]=snapshot(m,dump,step,level,label)
                epochs.append(a)
            delta[level]=fields["q"]-fields["n"]
            row[level]=analyse({"q":seed[level]},fields)
            if step==8 and level==14:
                for size,stats in row[level].items():
                    for method in ("centered","detrended"):
                        for model,values in stats[method].items():
                            for key,value in values.items():
                                np.testing.assert_allclose(value,ref[str(size)][method][model][key],rtol=1e-9,atol=1e-15)
        np.testing.assert_allclose(epochs,.01007596192292711 if step==8 else .0116998777905789,rtol=1e-10,atol=0)
        row["a"]=a
        if 14 in delta:
            for key,values in (("seed",seed),("difference",delta)):
                row[key]={count:compare(values[13],values[14],count) for count in (32,16,8)}
    print(json.dumps(result,indent=2,allow_nan=False))
