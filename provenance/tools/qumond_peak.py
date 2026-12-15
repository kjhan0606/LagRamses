"""Nested refinement of the peak and its neighbours at fixed source density."""
import json
from pathlib import Path
import numpy as np
from qumond_remap_source import solver
from qumond_remap_fft import owner,project
from paired_composite import topology


def refine(c,layers,*,pos=None):
    if pos is None:
        peak=np.argmax(c[:,6])
        if c[peak,1]!=5:
            raise ValueError("Expected L5 peak")
        pos=c[peak,2:5]
    def split(rows,flag):
        if not flag.any():
            return rows
        new=np.repeat(rows[flag],8,axis=0)
        new[:,1]+=1
        new[:,5]*=.5
        bits=np.indices((2,2,2)).reshape(3,8).T
        new[:,2:5]+=np.tile(bits-.5,(flag.sum(),1))*new[:,5,None]
        return np.vstack((rows[~flag],new))
    rows=c.copy()
    for depth,width in enumerate(layers,5):
        for level in range(3,depth):
            delta=rows[:,2:5]-pos
            distance=np.max(np.abs(delta-np.rint(delta)),axis=1)
            flag=(rows[:,1]==level)&(distance<(width+.5)/32+rows[:,5]/2)
            rows=split(rows,flag)
        for _ in range(4):
            left,right,_,_=topology(rows)
            flag=np.zeros(len(rows),bool)
            for a,b in ((left,right),(right,left)):
                flag[a[rows[a,1]+1<rows[b,1]]]=True
            if not flag.any():
                break
            rows=split(rows,flag)
        else:
            raise ValueError("Face balance failed")
    return rows


def case(step):
    pair=[]
    for j in (1,2):
        path=Path("off")/f"composite_epoch_{3*step+j:05d}_leaf.tsv"
        with path.open() as f:
            coeff,a0,*ext=map(float,next(f).split()[2:])
            if any(ext):
                raise ValueError("Unexpected external field")
        pair.append(np.loadtxt(path))
    c=min(pair,key=len)
    vol=c[:,5]**3
    ids=owner(c,64)
    refs=[project(c,n,coeff,a0) for n in (64,128)]
    def norm(g):
        return np.sqrt((g*g*vol[None,:,None]).sum(axis=(1,2)))
    scale=norm(refs[-1])
    results=[]
    for layers in ((),(2,),(4,),(6,),(4,0),(4,1),(4,2),(4,3)):
        f=refine(c,layers)
        idx=ids[tuple((f[:,2:5]*64).astype(int).T)]
        np.testing.assert_array_equal(f[:,6],c[idx,6])
        w=f[:,5]**3
        np.testing.assert_array_equal(np.bincount(idx,weights=w),vol)
        field,res=solver(f,coeff,a0)(f[:,6])
        avg=np.array([[np.bincount(idx,weights=w*g)/vol for g in vector.T] for vector in field]).transpose(0,2,1)
        errors=[(norm(avg-ref)/scale).tolist() for ref in refs]
        results.append(dict(layers=layers,leaves=len(f),peak_level=int(f[f[:,6]==max(c[:,6]),1].min()),
                            residual=res,errors=errors))
        print(step,layers,len(f),errors[-1],flush=True)
    prev=json.loads(Path("fft.json").read_text())["off"][step]["errors"]
    np.testing.assert_allclose(results[0]["errors"],[r["coarse"] for r in prev[1:]],rtol=1.e-10,atol=0.)
    return dict(step=step,peak= c[np.argmax(c[:,6]),2:5].tolist(),cases=results)


if __name__=="__main__":
    Path("peak.json").write_text(json.dumps([case(k) for k in range(3)],allow_nan=False,indent=2))
