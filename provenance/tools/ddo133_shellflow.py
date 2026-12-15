"""Keep the QUMOND monopole fixed while switching asymmetric forces to Newtonian."""
from ddo133_parity import (Path,sys,np,read,A,write_csv,get_context,RINGS,smooth,evolve,modes)
from ddo133_morphgrid import prepare,KPC
from ddo133_shellbound import solve
from itertools import product

def run(job):
    key,(g,F),halo,fit=job
    audit=[]; vals=[]
    for y,s in evolve(A,128,g,F,halo,smooth(*fit,11.),1.,12,True,min_steps=72,
                      reservoir=key["exchange"],joint=True):
        assert np.isfinite(y).all()
        audit.append(dict(**key,**s))
        vals.append(y)
    assert len(vals)==12
    return key,audit,np.stack(vals)

def main(base,images,out):
    inputs,_=prepare(base,images)
    jobs=[]; profiles=[]
    r=A*KPC
    for k in (0,9):
        q,d=[next(j for j in inputs if j[0]==k and j[4]==label)
             for label in (("qumond",0.,0.),("dc14",-.15,-.11))]
        mono,F=q[-1]
        g,N=d[-1]
        target=np.sqrt(mono*r)
        cases={"q":((mono,F),0*r),"switch":((mono,N),0*r),"dc14":((g,N),d[-2])}
        for name in ("positive","decreasing"):
            gap,v,den=solve(r,r*g,target,name=="decreasing")
            halo=v*v-r*g
            assert halo.min()>-1.e-8
            cases[name]=((g,N),halo)
            for i,a in enumerate(A):
                profiles.append(dict(view=k,law=name,arcsec=a,halo_v2=halo[i],density_proxy=den[i],
                                     vq=target[i],vfit=v[i]))
            print("fit",k,name,gap,max(abs((target-v)[np.isin(A,RINGS)])),flush=True)
        for name,(field,h) in cases.items():
            for op in (False,True):
                jobs.append((dict(view=k,law=name,exchange=op),field,h,q[2]))
    with get_context("spawn").Pool(4) as pool:
        output=pool.map(run,jobs,chunksize=1)
    audit=[]; coeff=[]; values={}
    old=read(base/"ddo133_parity_1754407/products/rings.csv")
    for key,stats,y in output:
        audit.extend(stats)
        k,name,op=key.values()
        values[k,name,op]=y
        if k==0 and name in ("q","dc14") and not op:
            prior=[z for z in old if z["law"]==name[0] and z["kind"]=="full" and float(z["width"])==11.]
            np.testing.assert_allclose(y[:,1].ravel(),[complex(float(z["real"]),float(z["imag"])) for z in prior],atol=1e-10,rtol=0)
        for s,vec in zip(stats,y):
            for a,(u,w) in zip(RINGS,vec.T):
                coeff.append(dict(**key,myr=s["myr"],arcsec=a,c1r=u.real,c1i=u.imag,c3r=w.real,c3i=w.imag))
    X=np.stack((np.ones(6),np.log(RINGS/132.)),axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    np.testing.assert_allclose(P@X,0,atol=1e-12)
    rows=[]
    norm=np.linalg.norm
    for k,op,name in product((0,9),(False,True),("switch","positive","decreasing","dc14")):
        q=values[k,"q",op]
        h=values[k,name,op]
        for i,v in enumerate(q):
            z=v-h[i]
            dist=norm(v-h,axis=(1,2))
            rows.append(dict(view=k,exchange=op,law=name,myr=10*(i+1),first=norm(z[0]),third=norm(z[1]),
                third_local=norm(z[1]@P),joint=norm(z),local=norm(z@P),age_free=dist.min(),
                age=10*(dist.argmin()+1),boundary=norm(z-(values[k,"q",not op]-values[k,name,not op])[i])))
            if i==5: print(k,op,name,*[round(rows[-1][j],5) for j in ("third","third_local","joint","local","age_free","age","boundary")])
    assert len(rows)==192
    out.mkdir()
    for name,tab in (("audit",audit),("coeff",coeff),("profiles",profiles),("distances",rows)):
        write_csv(out/(name+".csv"),tab)
if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
