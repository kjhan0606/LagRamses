"""Joint PA and tilt sensitivity with radial force recomputation at each geometry."""
from rar_apertures import measure
from ddo168_field import (fits,WCS,SkyCoord,samples,plane,match,volume,KPC_CM,UNITS_TIME_S,
                          A0_CGS,M_PER_KPC,discrete_reference,halo_parameters)
from ddo168_steady import tracer_slope,design,fitflow
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from ddo168_moments import read,write_table,R,SCALE,root
from ddo168_components import classify


def profile(rad,r,I,s,h):
    out = []
    for x in np.array_split(rad,20):
        k = np.exp(-.5*((r-x[:,None])/h)**2)/np.maximum(r,.015)
        dk = (r-x[:,None])*k/h**2
        P = I*s**2
        out.append(-x*((dk@P)-(k@P)*dk.sum(1)/k.sum(1))/(k@I))
    return np.concatenate(out)


def kernel(x,y):
    tree = cKDTree(np.column_stack((x,y)))
    sigma = 13.5*SCALE/np.sqrt(8*np.log(2))
    a = tree.sparse_distance_matrix(tree,4*sigma,output_type='coo_matrix')
    a.data = np.exp(-.5*(a.data/sigma)**2)
    return a.tocsr()


src,base,out = map(Path,sys.argv[1:4])
angles = (95.5,89.7,101.3)
fine = len(sys.argv)==5
if fine:
    assert sys.argv[4] in ('0','1','2')
    angles = (angles[int(sys.argv[4])],)
out.mkdir()
z = np.load(base/'ddo168_components_1756387/products/fits.npz')
old = read(base/'ddo168_steady_1756718/products/flows.csv')
P = z['params']
valid = classify(P[0])[0]&classify(P[1])[0]
pair = P[:,:,3:9].reshape(2,-1,2,3)
pair = np.take_along_axis(pair,pair[:,:,:,1].argsort(2)[...,None],axis=2)
diff = np.max(abs(pair[0,:,:,1]-pair[1,:,:,1]),axis=1)
area = pair[:,:,:,0]*pair[:,:,:,2]
choice = (area/np.maximum(area.sum(2,keepdims=True),1e-30)).mean(0).argmax(1)
K = kernel(z['x'][valid],z['y'][valid])

row, = [d for d in read(root/'ddo168_light_1755630/products/summary.csv') if d['method']=='all']
origin = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
image,hdr = fits.getdata(src/'UGC08320_irac1.fits',header=True)
st = samples(image,WCS(hdr).celestial,origin,130,True)
maps = {}
for name in ('NA','R'):
    w,hi = match(src/f'DDO168_{name}_X0_P_R.FITS',13.5)
    maps[name] = samples(hi,w,origin,240)
grid = np.arange(1,501)/100
cells = 512 if fine else 256
rows = []
checks = 0
assert valid.sum()==2166
for inc in (57.,63.,69.,46.5):
    for pa in angles:
        angle = np.deg2rad(pa)
        stars,_ = plane(st,inc,pa=angle)
        halo = halo_parameters(stars.sum(),0.,0.)
        # (x,y) were projected using the 95.5 degree basis on the sky.
        delta = np.deg2rad(pa-95.5)
        c,s = np.cos(delta),np.sin(delta)
        X = c*z['x']+s*z['y']
        Y = (-s*z['x']+c*z['y'])/np.cos(np.deg2rad(inc))
        radius = np.hypot(X,Y)
        r,t = radius[valid],np.arctan2(Y[valid],X[valid])
        projection = np.cos(t)*np.sin(np.deg2rad(inc))
        ring = abs(r[None,:]-R[:,None])<.24
        A = np.zeros((12,len(t)))
        B = np.column_stack([np.ones_like(t)]+[fn(m*t) for m in (1,2,3) for fn in (np.cos,np.sin)])
        for l,ok in enumerate(ring):
            assert np.linalg.cond(B[ok])<15
            A[4*l:4*l+4,ok] = np.linalg.pinv(B[ok])[[1,2,5,6]]
        np.testing.assert_allclose(A@B,np.tile(np.eye(7)[[1,2,5,6]],(3,1)),atol=1e-12)
        for k,(name,points) in enumerate(maps.items()):
            gas,_ = plane(points,inc,pa=angle)
            g,q = discrete_reference(volume(stars,gas,32,cells),1/cells,A0_CGS*UNITS_TIME_S**2/(32*KPC_CM))
            speed = np.sqrt(measure(g,q,halo,grid,0,0,512)*grid*M_PER_KPC)/1000
            del g,q
            for cut,tol in ((10,3),(25,3),(10,6),(25,6)):
                use = classify(P[0],cut)[2]&classify(P[1],cut)[2]&(diff<tol)
                a = P[k,:,:3].copy()
                a[use] = pair[k,use,choice[use]]
                I = a[:,0]*a[:,2]*valid
                flux = I[valid]
                los = a[valid,1]-190.
                y = A@los
                assert (y[::4]<0).all()
                y,los = -y,-los
                for h in (.25,.4):
                    for support in ('valid','zero'):
                        select = valid if support=='valid' else np.ones(len(I),bool)
                        inputs = radius[select],I[select],a[select,2],h
                        dp = profile(grid,*inputs)
                        slope = np.interp(r,grid,tracer_slope(grid,*inputs))
                        basis,_,_ = design(r,t,R,slope)
                        for model,v in zip(('q','nfw'),speed[1:]):
                            v2 = np.interp(r,grid,v*v-dp)
                            bad = (r>grid[-1])|(r<grid[0])|(v2<=0)
                            assert not bad[ring.any(0)].any()
                            weight = flux*(~bad)
                            denom = np.maximum(K@weight,1e-60)
                            raw = (K@(weight*projection*np.sqrt(np.maximum(0,v2))))/denom
                            key = dict(inc=inc,map=name,cells=cells,cut=cut,tol=tol,h=h,support=support)
                            d = fitflow(key,model,R,r,t,A,K,weight,y,A@raw,slope)
                            if pa==95.5 and inc!=46.5:
                                ref, = [b for b in old if b['model']==model and all(str(v)==b[u] for u,v in key.items())]
                                for col in ('joint','peak_U','peak_V','end_norm'):
                                    np.testing.assert_allclose(d[col],float(ref[col]),atol=1e-7,rtol=0)
                                checks += 1
                            field = (K@(weight[:,None]*basis))/denom[:,None]
                            ends = np.r_[0:4,8:12]
                            params = np.linalg.lstsq((A@field)[ends],(y-A@raw)[ends],rcond=None)[0]
                            err = los-raw-field@params
                            np.testing.assert_allclose((A@err)[4:8],[d[x] for x in ('c1','s1','c3','s3')],atol=1e-9)
                            rms = lambda a: np.sqrt(np.mean(a[ring[1]]**2))
                            d.update(pa=pa,nmid=int(ring[1].sum()),pixel=rms(err),raw=rms(los-raw),
                                     centred=err[ring[1]].std())
                            rows.append(d)
        group = rows[-64:]
        assert all(a['model']=='q' and b['model']=='nfw' for a,b in zip(group[::2],group[1::2]))
        def wins(col):
            return sum(a[col]<b[col] for a,b in zip(group[::2],group[1::2]))
        print(inc,pa,'q_wins',*[wins(col) for col in ('joint','pixel','centred')],
              'improved',sum(a['pixel']<a['raw'] for a in group),
              ' '.join(f'{col}={min(d[col] for d in group):.3f},{max(d[col] for d in group):.3f}'
                       for col in ('peak_U','pixel','raw','joint')),flush=True)
assert checks==(192 if 95.5 in angles else 0) and len(rows)==256*len(angles)
if fine:
    low = [a for a in read(base/'ddo168_orient_1756772/products/orientation.csv')
           if float(a['pa'])==angles[0]]
    assert len(low)==len(rows)
    for i in range(0,len(rows),64):
        hi,lo = rows[i:i+64],low[i:i+64]
        for a,b in zip(hi,lo):
            assert all(str(a[k])==b[k] for k in ('inc','map','cut','tol','h','support','model','pa','nmid'))
        for field in ('joint','pixel','centred'):
            def diff(group):
                values = np.array([float(a[field]) for a in group])
                return values[::2]-values[1::2]
            x,y = diff(lo),diff(hi)
            assert np.isfinite(x+y).all()
            print('resolution',hi[0]['inc'],angles[0],field,'flips',sum((x<0)!=(y<0)),
                  'max_change',abs(x-y).max(),'fine_range',y.min(),y.max())
write_table(out/'orientation.csv',rows)
print('reproduced',checks)
