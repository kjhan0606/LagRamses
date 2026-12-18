"""DDO 52 matched finest-spacing fields with variable disc coverage."""
import json
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from qumond_remap_fft import owner,uniform
from qumond_remap_source import solver
from paired_composite import topology

dense=sys.argv[-1:]==["--dense"]
if dense:
    sys.argv.pop()
if sys.argv[1:] not in ([],["--fine"],["--verify"],["--native"]):
    raise ValueError("Unknown mesh option")
verify = sys.argv[1:]==["--verify"]
native = sys.argv[1:]==["--native"]
N=512 if native else (256 if sys.argv[1:] else 128)
LEVEL=N.bit_length()-1
A0=1.2e-8*3.8707679655184575e15**2/1.974833652154475e23
COEFF=4*np.pi


def density(name):
    table=np.loadtxt(name+"_disc_map_code.dat.gz",skiprows=2)
    block=512//N
    surface=table.reshape(256,256,2).transpose(1,0,2).reshape(N//2,block,N//2,block,2).mean((1,3))
    surface=np.pad(surface,((N//4,N//4),(N//4,N//4),(0,0)))
    heights=np.array([.2565462950223418,.2])/64
    z=np.arange(N+1)/N-.5
    cdf=.5*np.sign(z[:,None])*(-np.expm1(-abs(z[:,None])/heights))
    rho=surface@np.diff(cdf,axis=0).T*N
    np.testing.assert_allclose(rho.mean(),table.sum()/512**2,rtol=1e-12)
    return rho


def faces(rows):
    if not (verify or native):
        return topology(rows)
    # The smaller dyadic face is wholly contained in its neighbour.
    # Emit equal faces only in the positive direction.
    size=int(1/rows[:,5].min())
    ids=owner(rows,size)
    span=(size*rows[:,5]).astype(int)
    corner=(size*rows[:,2:5]-span[:,None]/2).astype(int)
    result=[]
    for axis in range(3):
        for forward in (True,False):
            q=corner.copy()
            q[:,axis]=(q[:,axis]+(span if forward else -1))%size
            other=ids[tuple(q.T)]
            take=span<=span[other] if forward else span<span[other]
            i=np.flatnonzero(take)
            j=other[i]
            result.append((i if forward else j,j if forward else i,
                           np.full(len(i),axis),rows[i,5]**2))
    out=tuple(np.concatenate(x) for x in zip(*result))
    for side in out[:2]:
        np.testing.assert_array_equal(np.bincount(side,weights=out[3]),3*rows[:,5]**2)
    if verify:
        def ordered(parts):
            return np.column_stack(parts)[np.lexsort(parts[:3])]
        np.testing.assert_array_equal(ordered(out),ordered(topology(rows)))
    return out


def mesh(radius,height):
    rows=np.zeros((512,7))
    rows[:,1]=3
    rows[:,2:5]=(np.indices((8,)*3).reshape(3,-1).T+.5)/8
    rows[:,5]=.125
    bits=np.indices((2,)*3).reshape(3,-1).T-.5
    def split(flag):
        child=np.repeat(rows[flag],8,axis=0)
        child[:,1]+=1
        child[:,5]*=.5
        child[:,2:5]+=np.tile(bits,(flag.sum(),1))*child[:,5,None]
        return np.vstack((rows[~flag],child))
    for level in range(3,LEVEL):
        edge=64*(abs(rows[:,2:5]-.5)-rows[:,5,None]/2)
        rows=split((rows[:,1]==level)&np.all(edge<[radius,radius,height],axis=1))
    while True:
        l,r,_,_=faces(rows)
        flag=np.zeros(len(rows),bool)
        for i,j in ((l,r),(r,l)):
            flag[i[(rows[i,1]+1)<rows[j,1]]]=True
        if not flag.any():
            return rows
        if np.any(rows[flag,1]>=LEVEL-1):
            raise ValueError("Invalid face balance request")
        previous=len(rows)
        rows=split(flag)
        if not previous<len(rows)<=N**3:
            raise ValueError("No progress in face balance")


def rings(get):
    radius=np.array([36,72,108])*10300*np.pi/648000
    count=4096 if dense else 128
    phi=np.arange(count)*np.pi/(count//2)
    direction=np.array([np.cos(phi),np.sin(phi)])
    xy=N/2-.5+radius[:,None]*direction[:,None,:]*N/64
    coords=np.concatenate((xy,np.full((1,3,count),N/2-.5)))
    inward=sum(-direction[j]*map_coordinates(get(j),coords,order=1) for j in range(2))
    def sample(stride):
        med=np.median(inward[:,::stride],axis=1)
        if not np.isfinite(med).all() or min(med)<=0:
            raise ValueError("Invalid median")
        w=np.log(2)/np.log(3)
        return dict(g_over_a0=(med/A0).tolist(),bend=float(np.log10(med)@np.array([w-1,1,-w])))
    result=sample(1)
    if dense:
        result.update(n128=sample(32),n2048=sample(2))
    return result


def fft(rho):
    return [rings(lambda j:-v[j]) for v in uniform(rho,COEFF,A0)]


def main():
    sources={key:density(key) for key in ("natural","robust")}
    ref={key:fft(rho) for key,rho in sources.items()}
    cases=[]
    for radius,height in ((6,1),(8,1),(6,2),(8,2)):
        rows=mesh(radius,height)
        ids=owner(rows,N)
        mid=N//2
        pad=6*N//64
        if np.min(rows[ids[mid-pad:mid+pad,mid-pad:mid+pad,mid-1:mid+1],1])!=LEVEL:
            raise ValueError("Ring coverage")
        print("factor",radius,height,len(rows),flush=True)
        solve=solver(rows,COEFF,A0,iterative=verify or native,face_builder=faces)
        for key,rho in sources.items():
            avg=np.bincount(ids.ravel(),weights=rho.ravel())/(N*rows[:,5])**3
            np.testing.assert_allclose(avg@rows[:,5]**3,rho.mean(),rtol=1e-12)
            fields,res=solve(avg)
            amr=[rings(lambda j:v[ids,j]) for v in fields]
            matched=fft(avg[ids])
            cases.append(dict(radius=radius,height=height,leaves=len(rows),map=key,residual=res,
                              amr=amr,matched=matched))
            print(radius,height,len(rows),key,*[round(x[1]["bend"],7) for x in (amr,matched,ref[key])],flush=True)
        del solve,ids
    if dense:
        with open(f"prior{N}.json") as f:
            prior=json.load(f)
        def check(current,original):
            for x,y in zip(current,original,strict=True):
                for key in ("g_over_a0","bend"):
                    np.testing.assert_allclose(x["n128"][key],y[key],atol=1e-12,rtol=0)
        for k in ref:
            check(ref[k],prior["uniform"][k])
        for a,b in zip(cases,prior["cases"],strict=True):
            for k in ("map","radius","height","leaves"):
                if a[k]!=b[k]:
                    raise ValueError(k)
            for k in ("amr","matched"):
                check(a[k],b[k])
        print("Recovered all 128-angle fields",N)
    if verify:
        with open("reference.json") as f:
            old=json.load(f)["cases"]
        for a,b in zip(cases,old,strict=True):
            for key in ("radius","height","leaves","map"):
                assert a[key]==b[key]
            for x,y in zip(a["amr"],b["amr"],strict=True):
                np.testing.assert_allclose(x["g_over_a0"],y["g_over_a0"],rtol=1e-8,atol=0)
                np.testing.assert_allclose(x["bend"],y["bend"],rtol=0,atol=1e-9)
        print("Direct comparison passed",max(a["residual"] for a in cases))
    with open(f"extent{N}.json" if dense else "extent.json","x") as stream:
        json.dump(dict(uniform=ref,cases=cases),stream,indent=2,allow_nan=False)


if __name__ == "__main__":
    main()
