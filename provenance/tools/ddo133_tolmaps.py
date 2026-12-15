"""Finite tolerances on ten DDO 133 rings, with one halo per map and allowance."""
from pathlib import Path
import sys
import numpy as np
from ddo133_bendtol import bounds,R,RADII,GROUPS,selection,bends,M_PER_KPC,write_csv
from ddo133_bendmesh import exact_shape
from ddo133_shellbound import inputs,solve


def main(base,out):
    use=R>1.
    r=R[use]
    C=bends(selection(*GROUPS['broad']),10**np.eye(len(R))[use]).T
    assert C.shape==(20,10)
    rows=[]
    witnesses=[]
    limits={'kms':(.5,1.,2.,4.),'dex':(.02,.05,.10)}
    for key,g,q in inputs(base):
        if key['view']>=0 or key['mesh']!='fine':
            continue
        b,y=(x[use]*M_PER_KPC/1e6 for x in (g,q))
        v=np.sqrt(r*y)
        floor,u,_=solve(r,r*b,v,True,True)
        assert floor<.5
        pool=[(u/v)**2]
        if floor==0:
            pool.append(np.ones_like(v))
        else:
            w=exact_shape(r,b,y)[2]
            if w is not None:
                assert max(abs(C@np.log10(w/y)))<1e-10
                pool.append(w/y)
        lower={}
        for mode,ts in limits.items():
            for t in ts:
                lo,_,_,ratio,_=bounds(r,b,y,C,t,True,dex=mode=='dex')
                lower[mode,t]=lo
                pool.append(ratio)
        for mode,ts in limits.items():
            def distance(x):
                return max(abs(np.log10(x) if mode=='dex' else v*(np.sqrt(x)-1)))
            def score(x):
                return max(abs(C@np.log10(x)))
            previous=1.
            for t in ts:
                lo=lower[mode,t]
                best=min((x for x in pool if distance(x)<=t+1e-8),key=score)
                hi=score(best)
                rho=np.diff(np.r_[0.,r*r*(y*best-b)])/np.diff(np.r_[0.,r**3])
                assert min(rho)>-1e-7 and max(np.diff(rho))<1e-7
                assert lo<=hi+1e-9 and hi<=previous
                previous=hi
                tag=dict(**key,mode=mode,tol=t)
                rows.append(dict(**tag,lower=lo,upper=hi,actual=distance(best)))
                for a,x in zip(RADII[use],best):
                    witnesses.append(dict(**tag,ring=a,total_over_q=x))
    assert len(rows)==336
    out.mkdir()
    write_csv(out/'limits.csv',rows)
    write_csv(out/'witness.csv',witnesses)
    print('centre unit cap min_lower max_upper then yes/no/open at .001 .005 .010 .020 dex')
    for centre in ('iorio','p3'):
        for mode,ts in limits.items():
            for t in ts:
                part=[x for x in rows if x['origin']==centre and x['mode']==mode and x['tol']==t]
                assert len(part)==24
                counts=[]
                for cut in (.001,.005,.010,.020):
                    yes=sum(x['upper']<=cut for x in part)
                    no=sum(x['lower']>cut for x in part)
                    counts.append(f'{yes}/{no}/{24-yes-no}')
                print(centre,mode,t,min(x['lower'] for x in part),max(x['upper'] for x in part),*counts)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
