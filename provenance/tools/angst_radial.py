"""Test all radial pairs from two VLA-ANGST discs without reading kinematics."""
import json
import os
import sys
from itertools import product, combinations
from pathlib import Path

import numpy as np

from angst_field import measure, solve, radii, read_csv, write_csv
from ngc2403_external_halo import halo_parameters, dm_v2, M_PER_KPC

geos = list(product(("1_25p5","1_26p5","2_25p5","2_26p5"), ("0.2","0.0")))
names = ("DDO99","DDO190")
pairs = list(combinations(range(3),2))
assert list(radii)==[40,72,104]

def vs(B,Q,N,r,i,j):
    def U(g):
        speed=np.sqrt(g*r*M_PER_KPC*1.e-16)
        return speed[j]-np.sqrt(r[j]/r[i])*speed[i]
    # Accelerations here use 10^-10 m/s^2.
    assert min(B)>0 and min(Q)>0 and min(N)>0
    scalar = .5*B*(1+np.sqrt(1+4.8/B))
    return dict(bi=B[i],bo=B[j],offset=np.log10(B[j]/B[i]),
                q=U(Q),scalar=U(scalar),nfw=U(N),gap=U(Q)-U(scalar))

def run(meta,images,maps):
    rank=int(os.environ["SLURM_PROCID"])
    assert int(os.environ["SLURM_NTASKS"])==8
    iso,t=geos[rank]
    beams=read_csv(Path("beams.csv"))
    tables=[read_csv(Path("old_angst_"+k+".csv")) for k in
            ("orient_1764027","orient_1764028","phase_geometry_1798365")]
    pts,roots=[],[]
    for mode,image in product(("base","fine"),("natural","robust")):
        calls=[]
        def evaluate(sources,n,dx,unit,planes):
            assert planes is None
            calls.append((sources,n,dx,unit))
            return solve(sources,n,dx,unit)
        rows,bank=measure(meta,images,maps,mode,iso,t,export=False,
                          field_solver=evaluate,gas_weighting=image)
        assert len(calls)==len(bank)==4 and len(rows)==12
        for row in rows:
            if image=="natural":
                source=tables[int(mode=="fine")]
                old,=[s for s in source if s["name"]==row["name"] and s['iso']==iso
                       and s['thickness']==t and float(s['ml'])==row['ml'] and int(s['arcsec'])==row['arcsec']]
                keys=['bar','qumond','nfw','kpc','vq','vnfw']
                np.testing.assert_allclose([row[k] for k in keys],[float(old[k]) for k in keys],rtol=1e-9,atol=0)
            if mode=="base":
                old,=[s for s in tables[2] if s['weighting']==image and s["name"]==row["name"]
                       and s['iso']==iso and s['thickness']==t and float(s['ml'])==row['ml']
                       and int(s['arcsec'])==row['arcsec']]
                np.testing.assert_allclose([row['bar'],row['qumond']],
                     [float(old['bar'])/100,float(old['qumond'])/100],rtol=1e-9,atol=0)
        used=dict(zip(bank,calls,strict=True))
        for name in names:
            beam,=[s for s in beams if s['name'].replace(' ','')==name and
                   (s['isophote'],s['thickness'],s['weighting'])==(iso,t,image)]
            width,bound=[float(beam[k]) for k in ('width_arcsec','major_bound_arcsec')]
            assert 0<width<=bound+1.e-10
            k0,k1=[f'{name}_{ml}_0' for ml in (.5,.7)]
            (gas,stars),n,dx,unit=used[k0]
            np.testing.assert_allclose(used[k1][0][1][2],stars[2]*1.4,rtol=1e-13)
            np.testing.assert_array_equal(used[k1][0][0][2],gas[2])
            r=radii*unit
            v0,v1=[bank[key].mean(axis=-1) for key in (k0,k1)]
            for i,j in pairs:
                sep=int(radii[j]-radii[i])
                args=dict(name=name,iso=iso,t=t,image=image,mode=mode,inner=int(radii[i]),
                          outer=int(radii[j]),width=width,bound=bound,beams=sep/width,
                          conservative=sep/bound)
                for ml,vals in ((.5,v0),(.7,v1)):
                    pts.append(dict(**args,ml=ml,**vs(*vals,r,i,j)))
                d0,d1=[v[0,j]-v[0,i] for v in (v0,v1)]
                if d0*d1>0:
                    continue
                assert d0!=d1
                fraction=d0/(d0-d1)
                ml=.5+.2*fraction
                assert .5<=ml<=.7
                x,y,m,h=stars
                scaled=m*(ml/.5)
                b,q=np.array(solve([gas,(x,y,scaled,h)],n,dx,unit)).mean(axis=-1)
                np.testing.assert_allclose(b,(1-fraction)*v0[0]+fraction*v1[0],rtol=1e-9,atol=0)
                mass,rs,c=halo_parameters(scaled.sum(),0.,0.)
                halo=dm_v2(r,mass,rs,c)*1e16/(r*M_PER_KPC)
                result=vs(b,q,b+halo,r,i,j)
                assert abs(result['offset'])<1.e-9 and abs(result['scalar'])<1.e-7
                roots.append(dict(**args,ml=ml,**result))
        print(rank,mode,image,len(pts),len(roots),flush=True)
    assert len(pts)==48
    Path(f'part_{rank}.json').write_text(json.dumps([pts,roots],allow_nan=False))

def match(group,tol):
    # Positive endpoints and linearity guarantee positive forces throughout.
    lo,hi=0.,1.
    for u,v in group:
        for a,b in [('bi','bo'),('bo','bi')]:
            x,y=[r[a]-10**tol*r[b] for r in (u,v)]
            if max(x,y)<=0:
                continue
            if min(x,y)>0:
                return None
            root=x/(x-y)
            if x>0:
                lo=max(lo,root)
            else:
                hi=min(hi,root)
    if lo>hi:
        return None
    for z in (lo,hi):
        for u,v in group:
            i,j=[(1-z)*u[k]+z*v[k] for k in ('bi','bo')]
            assert abs(np.log10(j/i))<=tol+1e-12
    return [.5+.2*lo,.5+.2*hi]

def collect():
    data,roots=[],[]
    for rank,geo in enumerate(geos):
        d,r=json.loads(Path(f'part_{rank}.json').read_text())
        assert all((s['iso'],s['t'])==geo for s in d+r)
        data+=d
        roots+=r
    assert len(data)==384
    def span(rows,key):
        return [min(s[key] for s in rows),max(s[key] for s in rows)] if rows else None
    summary={}
    intervals=[]
    for name,(i,j) in product(names,pairs):
        a,b=int(radii[i]),int(radii[j])
        sub=lambda seq:[s for s in seq if (s['name'],s['inner'],s['outer'])==(name,a,b)]
        trials=sub(data)
        group=list(zip(trials[::2],trials[1::2],strict=True))
        assert len(group)==32
        assert all(u['ml']==.5 and v['ml']==.7 and all(u[k]==v[k] for k in
                   ['iso','t','image','mode']) for u,v in group)
        exact=sub(roots)
        assert len(exact)==sum(u['offset']*v['offset']<=0 for u,v in group)
        for u,v in group:
            m=match([(u,v)],.03)
            intervals.append({k:u[k] for k in ('name','iso','t','image','mode','inner','outer','beams','conservative')}
                             |dict(low=m[0] if m else '',high=m[1] if m else ''))
        valid=[s for s in trials if abs(s['offset'])<=.03]
        row=dict(common03=match(group,.03),common05=match(group,.05),
                 within03=len(valid),resolved03=sum(s['beams']>=2 for s in valid),
                 robust03=match([(u,v) for u,v in group if u['image']=='robust'],.03),
                 roots=len(exact),resolved_roots=sum(s['beams']>=2 for s in exact),
                 beams=span(trials,'beams'),conservative=span(trials,'conservative'),
                 exact={k:span(exact,k) for k in ('ml','q','nfw')},
                 selected={k:span(valid,k) for k in ('q','scalar','nfw','gap')},
                 all={k:span(trials,k) for k in ('offset','q','scalar','nfw','gap')})
        summary[f'{name}_{a}_{b}']=row
    write_csv(Path('pairs.csv'),data)
    write_csv(Path('intervals.csv'),intervals)
    if roots:
        write_csv(Path('exact.csv'),roots)
    else:
        Path('exact.csv').write_text(','.join(data[0])+'\n')
    print(json.dumps(summary,indent=2,allow_nan=False))

if len(sys.argv)>1:
    run(*map(Path,sys.argv[1:]))
else:
    collect()
