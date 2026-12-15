"""Compare the even part of baryonic triplets between discs before velocity access."""
from pathlib import Path
import sys
from itertools import combinations, product
import numpy as np
from mhongoose_projection import INDEX, BEND, M_PER_KPC, dm_v2, empirical_rar
from mhongoose_odd import CASES, CONFIGS, MESHES, NORMS, RADII, RAYS
from mhongoose_nfield import CASES as PLANES, SCALE
from ngc1744_histories import read, save


def profiles(base):
    for family,cases in [('odd_1752289',CASES),('nfield_1752801',PLANES)]:
        for i,(tag,origin) in enumerate(cases):
            folder = base/f'mhongoose_{family}_{i}/products'
            new = family.startswith('nfield')
            gal = 'NGC5068' if new else tag
            masses = read(folder/('parameters.csv' if new else 'mass.csv'))
            with np.load(folder/('fields.npz' if new else 'samples.npz')) as z:
                rad = RADII*SCALE if new else z['radii_kpc']
                for mesh,cfg,ml in product(MESHES,CONFIGS,(.5,) if new else NORMS):
                    m, = [x for x in masses if x['map']==cfg and int(x['mesh'])==mesh and float(x.get('ml',.5))==ml]
                    if new:
                        key = f'{mesh}_{cfg}_'
                        g,q = [z[key+law][0][:,RAYS] for law in 'gq']
                        for law,x in zip('gq',(g,q)):
                            np.testing.assert_allclose(x.mean((1,2)),z[key+law][1][:,RAYS].mean((1,2)),atol=1e-23,rtol=0)
                        cover,clean = z[key+'paired'],z[key+'clean']
                    else:
                        assert str(z['galaxy'])==gal and str(z['origin'])==origin
                        key = f'{cfg}_{mesh}_{ml:.1f}_'
                        g,q = [z[key+law+'_rays'] for law in 'gq']
                        cover = clean = z[cfg+'_paired']
                    assert g.shape==q.shape==(13,2,11) and np.isfinite([g,q]).all()
                    dm = dm_v2(rad,*[float(m[x]) for x in ('m200_msun','r200_kpc','c200')])*1e6/(rad*M_PER_KPC)
                    x,y = g.mean((1,2)),q.mean((1,2))
                    for j,idx in enumerate(INDEX):
                        info = dict(gal=gal,origin=origin,plane=tag if new else 'single',cfg=cfg,
                                    mesh=mesh,ml=ml,arc=int(RADII[idx[1]]),kpc=rad[idx[1]],
                                    covered=int(cover[idx].all()),clean=int(clean[idx].all()))
                        valid = bool(np.all(x[idx]>0) and np.all(y[idx]>0))
                        vals = np.full(5,np.nan)
                        if valid:
                            vals[:3] = np.log10(x[idx])
                            vals[3] = BEND[j]@np.log10(y[idx]/empirical_rar(x[idx]))
                            vals[4] = BEND[j]@np.log10(y[idx]/(x[idx]+dm[idx]))
                        yield dict(**info,**dict(zip(('left','mid','right','q_local','q_nfw'),vals)))


def main(base,out):
    out.mkdir()
    data = list(profiles(base))
    assert len(data)==648
    save(out/'profiles.csv',data)
    rows,summary = [],[]
    for scope in ('nominal','maps_mesh','centres','available_ml'):
        groups = {}
        for r in data:
            if scope!='available_ml' and r['ml']!=.5:
                continue
            if scope in ('nominal','maps_mesh') and (r['origin']!='p3' or r['plane']=='outer'):
                continue
            if scope=='nominal' and (r['mesh']!=512 or r['cfg']!=CONFIGS[0]):
                continue
            groups.setdefault((r['gal'],r['arc']),[]).append(r)
        for a,b in combinations(sorted({k[0] for k in groups}),2):
            pairs = []
            for i,j in product(RADII[2:-2].astype(int),repeat=2):
                u,v = groups[a,i],groups[b,j]
                if not all(r['covered'] and np.isfinite(r['left']) for r in u+v):
                    continue
                def arr(seq):
                    return np.array([[r[k] for k in ('left','mid','right','q_local','q_nfw')] for r in seq])
                d = arr(u)[:,None,:]-arr(v)[None,:,:]
                gap = np.max(np.abs(d[:,:,:3]))
                row = dict(scope=scope,a=a,b=b,r1=i,r2=j,clean=int(all(r['clean'] for r in u+v)),
                           gap=gap,midgap=np.max(abs(d[:,:,1])),local_lo=d[:,:,3].min(),local_hi=d[:,:,3].max(),
                           nfw_lo=d[:,:,4].min(),nfw_hi=d[:,:,4].max())
                pairs.append(row)
            rows.extend(pairs)
            for safe in (0,1):
                pool = [r for r in pairs if not safe or r['clean']]
                summary.append(dict(scope=scope,a=a,b=b,sector=safe,count=len(pool),
                                    mid=sum(r['midgap']<=.05 for r in pool),
                                    triple=sum(r['gap']<=.05 for r in pool),
                                    best=min((r['gap'] for r in pool),default='')))
    save(out/'pairs.csv',rows)
    save(out/'summary.csv',summary)
    for r in summary:
        if r['sector']==0:
            print(*r.values())


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
