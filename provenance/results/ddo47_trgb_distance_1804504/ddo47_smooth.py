"""Smooth halo forecasts for DDO 47 using both HI reductions."""
from pathlib import Path
import argparse
import numpy as np
from ddo47_bounds import read, write_table, M_PER_KPC, G, DARK_FRACTION
from ngc2403_external_halo import halo_structure, nfw_f, halo_parameters

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("base", type=Path)
parser.add_argument("out", type=Path)
parser.add_argument("mode", nargs="?", choices=["wide"])
parser.add_argument("--distance-mpc", type=float, default=5.2)
args = parser.parse_args()
base, out = args.base, args.out
wide = args.mode == "wide"
scale = args.distance_mpc / 5.2
if not np.isfinite(scale) or scale <= 0:
    parser.error("distance must be positive and finite")
out.mkdir()
data = [d for i in range(6) for d in read(base/f'ddo47_outer_1756508_{i}/products/rings.csv')]
stars = read(base/'ddo47_outer_1756508_0/products/summary.csv')
rc0 = 1.75*1.67834699*1.37*scale
results, rings, central = [], [], []


def solve(key, size):
    def values(k):
        return np.array([[float(d[k]) for d in data if d['map']==name and all(d[t]==key[t] for t in key)]
                         for name in ('NA','R')])
    r = values('r')[0]
    assert len(r)==7 and np.all(values('r')==r) and np.all(np.diff(r)>0)
    # Homologous 3D baryons at fixed angular coordinates. Mass scales as
    # distance squared, so both baryonic and QUMOND accelerations are invariant.
    r = r*scale
    q = values('vq')*np.sqrt(scale)
    b = values('bar')*r*M_PER_KPC/1e6
    sin = np.sin(np.deg2rad(float(key['inc'])))
    ms = next(float(t['stars']) for t in stars if t['ml']==key['ml'])
    m0 = halo_parameters(ms*scale**2,0.,0.)[0]
    dm,dc = np.meshgrid(np.linspace(-.2,.2,size),np.linspace(-.1,.1,size))
    dm,dc = dm.ravel(),dc.ravel()
    if wide:
        dm,dc = 3*dm,2*dc
    mass = m0*10**dm
    radius,c = halo_structure(mass,dc)
    h = G*DARK_FRACTION*mass[:,None]*nfw_f(r*(c/radius)[:,None])/nfw_f(c)[:,None]/r
    zero = len(mass)//2
    if scale == 1.:
        np.testing.assert_allclose(np.sqrt(b+h[zero]),values('vhalo'),rtol=1e-11)
    else:
        from ngc2403_external_halo import dm_v2
        np.testing.assert_allclose(h[zero], dm_v2(r,*halo_parameters(ms*scale**2,0.,0.)),rtol=1e-11)
        for name, qmap, hmap in zip(('NA','R'),q,np.sqrt(b+h[zero])):
            central.append(dict(**key,map=name,distance_mpc=args.distance_mpc,rlo=r[0],rhi=r[-1],
                                m200=m0, q_increment=sin*(qmap[-1]-qmap[0]),
                                nfw_increment=sin*(hmap[-1]-hmap[0])))
    for kind in ('NFW','size','free'):
        for fit,index in [('all',np.arange(7)),('ends',np.array([0,6]))]:
            def prediction(x,idx):
                factor = 1.
                if kind!='NFW':
                    rc = x if kind=='free' else np.full_like(x,rc0)
                    factor = np.tanh(r[idx]/rc[:,None])/np.tanh(radius/rc)[:,None]
                    if kind=='size':
                        factor = factor**x[:,None]
                return np.sqrt(b[:,idx]+(h[:,idx]*factor)[:,None,:])
            lo = np.full_like(mass,.05 if kind=='free' else 0.)
            hi = np.full_like(mass,20. if kind=='free' else 1.)
            # Signed errors decrease in n or core radius. Balance the extrema.
            if kind!='NFW':
                for _ in range(34):
                    mid = (lo+hi)/2
                    diff = prediction(mid,index)-q[:,index]
                    up = diff.min((1,2))+diff.max((1,2))>0
                    lo,hi = np.where(up,mid,lo),np.where(up,hi,mid)
            v = prediction((lo+hi)/2,np.arange(7))
            res = sin*(v-q)
            train = abs(res[:,:,index]).max((1,2))
            # For nonunique endpoint fits use the closest grid point to central priors.
            candidates = np.flatnonzero(train<=train.min()+1e-7)
            j = candidates[np.argmin((dm[candidates]/.2)**2+(dc[candidates]/.1)**2)]
            x = (lo[j]+hi[j])/2
            gap = 2*np.log10(q/v[j])[:,[0,3,6]]@[-.5,1.,-.5]
            inside = abs(res[:, :,1:-1]).max((1,2))
            tag = dict(**key,grid=size,model=kind,fit=fit)
            results.append(dict(**tag,dm=dm[j],dc=dc[j],mass=mass[j],c=c[j],
                                rc=x if kind=='free' else rc0 if kind=='size' else 0.,
                                n=x if kind=='size' else float(kind=='free'),train=train[j],
                                peak=abs(res[j]).max(),inner=inside[j],ties=len(candidates),
                                inner_min=inside[candidates].min(),inner_max=inside[candidates].max(),
                                bend_NA=gap[0],bend_R=gap[1]))
            for i,name in enumerate(('NA','R')):
                for k,d in enumerate(r):
                    rings.append(dict(**tag,map=name,r=d,vq=q[i,k],vh=v[j,i,k],los=res[j,i,k]))


for ref in read(base/'ddo47_separate_1756563/products/summary.csv'):
    if ref['window']=='outer':
        key = {k:ref[k] for k in ('inc','cells','ml')}
        if wide:
            if key["cells"]=="512":
                solve(key,161)
            continue
        solve(key,41)
        if key['cells']=='512':
            solve(key,81)
assert len(results)==(18 if wide else 90) and len(rings)==14*len(results)
write_table(out/'summary.csv',results)
write_table(out/'rings.csv',rings)

if central:
    write_table(out/'photometric_halo.csv',central)
