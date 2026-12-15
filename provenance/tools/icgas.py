"""Projected velocity signatures from the fixed IC 5152 fields, without measured velocities."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from astropy.io import fits
from ngc1744_beam_null import beam_weights
from rar_annulus import CS,evolve
from ic5152 import maps,project,fields,ROT,R,RAYS,SCALE,halo_parameters,dm_v2,M_PER_KPC,save

S = np.sin(np.deg2rad(46.))
PHI = np.arange(64)*np.pi/32
A = R.ravel()
ray = PHI[RAYS]
targets = A[:,None,None,None]*np.stack([np.cos(ray),np.sin(ray)],axis=-1)
bend = []
for r in R:
    l,m,h = np.log(r)
    bend.append([(m-h)/(h-l),1,(l-m)/(h-l)])
bend = np.array(bend)

def profile(gas):
    xy,m = gas
    edges = np.arange(0.,441.,8.)
    r = np.linalg.norm(xy,axis=0)/SCALE
    area = np.diff(edges**2)
    surface = np.histogram(r,edges,weights=m)[0]/area
    def f(a):
        z = ((edges[1:]+edges[:-1])/2-a)/24
        w = np.exp(-.5*z*z)
        den = w@surface[:,None]/w.sum(axis=1,keepdims=True)
        slope = -a/24*(w*z*(surface-den)).sum(axis=1,keepdims=True)/(w.sum(axis=1,keepdims=True)*den)
        return den/surface.max(),slope
    return f

def covariance(folder):
    h = fits.getheader(folder/'LVHIS078.na.mom0.fits')
    ang = np.deg2rad(h['BPA'])+np.array([0,np.pi/2])
    beam = np.array([h['BMAJ'],h['BMIN']])*3600
    axes = ROT@np.stack((np.sin(ang),np.cos(ang)))
    return (axes*(beam**2/(8*np.log(2))))@axes.T

def projector(a,n,cov):
    theta = np.arange(n)*2*np.pi/n
    points = a[:,None,None]*np.stack((np.cos(theta),np.sin(theta)),axis=1)
    W,valid = beam_weights(points.reshape(-1,2),np.repeat(a,n),targets,cov)
    assert valid.all() and n%64==0
    np.testing.assert_allclose(W@np.ones(len(a)*n),1,atol=1e-12)
    ii = np.searchsorted(a,A)
    np.testing.assert_array_equal(a[ii],A)
    az = RAYS*(n//64)
    np.testing.assert_allclose(points[ii][:,az],targets,atol=1.e-12)
    np.testing.assert_allclose(points[ii][:,az].sum(axis=1),0,atol=1.e-12)
    def view(u,v,rho):
        los = S*(u*np.sin(theta)+v*np.cos(theta))
        raw = los[ii][:,az]
        blurred = ((W@(rho*los).ravel())/(W@rho.ravel())).reshape(raw.shape)
        result = []
        for obs in (raw,blurred):
            # Opposite sides add in projected signed velocity.
            pairs = obs.sum(axis=1).reshape(2,3,11)
            avg = np.einsum('ij,ijk->ik',bend,pairs)
            np.testing.assert_allclose(avg,np.einsum('ij,ijk->ik',bend,pairs+100),atol=1.e-11)
            result.append(avg)
        return np.array(result)
    dummy = np.ones((len(a),n))
    np.testing.assert_allclose(view(dummy,80*dummy,dummy),0,atol=1e-10)
    return view

def polar(plane,a):
    t = np.arange(512)*np.pi/256
    x,y = np.cos(t),np.sin(t)
    coord = 127.5+16*a[:,None]*SCALE*np.stack([x,y])[:,None,:]
    gx,gy = np.array([map_coordinates(g,coord,order=1,cval=np.nan) for g in plane])*M_PER_KPC/1.e6
    projected = np.stack((gx*x+gy*y,gy*x-gx*y))
    assert np.isfinite(projected).all()
    return -projected[0].mean(axis=1),{k:2*(projected*np.exp(-1j*k*t)).mean(axis=2) for k in range(1,5)}

def run(folder,parent,case,spacing,pattern,reservoir,*,density_hook=None,blocks=6):
    assert blocks in (6,12)
    key,ml = [('LVHIS',.5),('S4G',.5),('LVHIS',.7),('S4G',.7)][case]
    assert spacing in (2,4)
    a = np.arange(32.,337.,spacing)
    n = 512//spacing
    view = projector(a,n,covariance(folder))
    origin,star,gas,_ = next(v for v in maps(folder,4) if v[0]==key)
    s,g = project(star,16,256)*ml/.5,project(gas,16,256)
    bn,qn = fields(s,g,16,256,return_planes=True)
    with np.load(parent/'fields.npz') as f:
        offsets = np.moveaxis(targets,-1,0)
        unit = offsets/A[:,None,None]
        for field,k in [(bn,'b'),(qn,'q')]:
            force = np.array([map_coordinates(v,127.5+offsets*SCALE*16,order=1) for v in field])
            np.testing.assert_allclose(-(force*unit).sum(0).reshape(2,3,2,11),f[f'{key}_{ml}_{k}'],atol=1e-23)
    f = profile(gas)
    d,slope = f(a[:,None])
    if density_hook is not None:
        density_hook('initial','initial',0,np.broadcast_to(d,(len(a),n)))
    eps = 1.e-3
    slope_fd = -a[:,None]*np.log(f(a[:,None]+eps)[0]/f(a[:,None]-eps)[0])/(2*eps)
    np.testing.assert_allclose(slope,slope_fd,atol=1e-7)
    rows,checks = [],[]
    print(key,ml,spacing,pattern,reservoir,flush=True)
    for law,plane in [('q',qn),('h',bn)]:
        mono,F = polar(plane,a)
        halo = np.zeros_like(a) if law=='q' else dm_v2(a*SCALE,*halo_parameters(s.sum(),0.,0.))
        v2 = mono*a*SCALE+halo-CS**2*slope[:,0]
        print(law,'minimum speed squared',v2.min(),a[v2.argmin()],flush=True)
        assert np.all(v2>0)
        for modes in ('even','full'):
            applied = F if modes=='full' else {k:F[k] for k in (2,4)}
            density = []
            def render(u,v):
                den = density.pop()
                if density_hook is not None:
                    density_hook(law,modes,render.myr,den)
                    render.myr += 10
                return view(u,v,den)
            render.myr = 10
            for obs,check in evolve(a,n,mono,applied,halo,f,1.,blocks,True,KPC=SCALE,SINE=S,
                    RINGS=A,min_steps=48 if spacing==4 else 96,projector=render,
                    density_observer=density.append,pattern=pattern,damping=.5,reservoir=reservoir):
                assert np.isfinite(obs).all() and not density
                if modes=='even':
                    np.testing.assert_allclose(obs,0,atol=1e-9)
                checks.append(dict(law=law,modes=modes,**check))
                for j,mid in enumerate(R[:,1]):
                    for i,beam in enumerate(('intrinsic','LVHIS')):
                        v = obs[i,j]
                        rows.append(dict(origin=key,ml=ml,spacing=spacing,pattern=pattern,
                          reservoir=int(reservoir),law=law,modes=modes,myr=check['myr'],mid=mid,
                          beam=beam,mean_kms=v.mean(),**{f'p{k}':x for k,x in enumerate(v)}))
    assert len(rows)==16*blocks and len(checks)==4*blocks
    save('response.csv',rows)
    save('checks.csv',checks)

if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]),*map(int,sys.argv[3:]))
