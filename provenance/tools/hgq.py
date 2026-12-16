"""NGC 4414 periodic QUMOND response at fixed baryonic maps."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import label
from astropy.io import fits
from astropy.constants import G,M_sun,pc
from lvhis_na import read,save,position,WCS

root = Path(sys.argv[1])
src = Path('provenance/results')
unit = np.column_stack([f(np.arange(-5,6)*np.pi/32) for f in (np.cos,np.sin)])
r = np.arange(40,137,16)
rays = np.stack([unit,-unit])
points = (r[:,None,None,None]*rays).reshape(-1,2)
scale = G.value*M_sun.value/pc.value**2/1e-10
light = 1e6/3631*10**(.4*6.02)/100

def spread(e,n,weight,mat,count):
    # Approximate each footprint by its local linear WCS parallelogram.
    u = (np.arange(count)+.5)/count-.5
    shifts = np.array(np.meshgrid(u,u)).reshape(2,-1).T@mat.T*3600
    return ((e[:,None]+shifts[:,0]).ravel(),(n[:,None]+shifts[:,1]).ravel(),
            np.repeat(weight/count**2,count**2))

sources = []
for phot in read(src/'hgphot_inputs/phot.csv'):
    name = phot['object']
    if name!="NGC4414":
        continue
    c = position(phot)
    gas, = [a for a in read(src/'hgunit_1762228/summary.csv') if a['name']==name]
    I,h = fits.getdata(root/'moment0'/(name+'-HR_mom0m.fits'),header=True)
    I = I.squeeze()
    ok = np.isfinite(I)&(I>0)
    comp,_ = label(ok)
    take = comp==np.bincount(comp[ok],weights=I[ok]).argmax()
    im,H = fits.getdata(root/'s4g'/(name+'.phot.1.fits'),header=True)
    mask = fits.getdata(root/'s4g'/(name+'.1.final_mask.fits'))
    def grid(hdr,sel,sip):
        w = WCS(hdr).celestial
        if not sip:
            w.sip = None
        y,x = np.where(sel)
        a = w.pixel_to_world(x,y).transform_to(c.skyoffset_frame())
        return a.lon.arcsec,a.lat.arcsec,w.proj_plane_pixel_area().value*3600**2
    X,Y,pix = grid(h,take,True)
    mass = I[take].astype(float)*pix*float(gas['sigma'])*1.36
    gas_input = spread(X,Y,mass,WCS(h).celestial.pixel_scale_matrix,8)
    for mode,folder in [('sip','hgmask_1762207'),('tan','hgtan_1762213')]:
        if mode!='tan':
            continue
        sky, = [a for a in read(src/folder/'summary.csv') if a['name']==name]
        cx,cy = WCS(H).celestial.world_to_pixel(c)
        y,x = np.indices(im.shape)
        roi = (x-cx)**2+(y-cy)**2<260**2
        E,N,area = grid(H,roi,mode=='sip')
        for case in read(src/'hgphot_1762155/cases.csv'):
            if case['name']!=name or case['key']!='1_25p5' or float(case['thick'])!=.2:
                continue
            pa = np.deg2rad(float(case['pa']))
            def rotate(e,n):
                return e*np.sin(pa)+n*np.cos(pa),(e*np.cos(pa)-n*np.sin(pa))/float(case['q'])
            a,b = rotate(E,N)
            rad = np.hypot(a,b)
            cut = rad<176
            bins = (rad[cut]//4).astype(int)
            z = im[roi][cut].astype(float)-float(sky['sky'])
            valid = np.isfinite(z)&(mask[roi][cut]==0)
            profile = np.array([np.median(z[(bins==i)&valid]) for i in range(44)])
            assert np.isfinite(profile).all()
            flux = np.maximum(np.where(valid,z,profile[bins]),0)*area*light
            star_input = spread(E[cut],N[cut],flux,WCS(H).celestial.pixel_scale_matrix,2)
            def source(data):
                x,y,m = data
                return (*rotate(x,y),m)
            sources.append((source(gas_input),source(star_input)))
(gas_source,star_source), = sources

from scipy.ndimage import map_coordinates
from analyze_qumond_spherical_reference import discrete_reference,A0_CGS

def volume(n,dx,H,ml,gas_weight=1.):
    rho = np.zeros((n,n,n))
    for (x,y,m),h,weight in [(gas_source,H/2,gas_weight),(star_source,H,ml)]:
        if weight==0:
            continue
        uv = np.array([x,y])/dx+n/2-.5
        low = np.floor(uv).astype(int)
        assert low.min()>=0 and low.max()<n-1, (low.min(),low.max(),n)
        a,b = uv-low
        plane = np.zeros((n,n))
        for i,wx in enumerate((1-a,a)):
            for j,wy in enumerate((1-b,b)):
                np.add.at(plane,(low[0]+i,low[1]+j),m*wx*wy)
        np.testing.assert_allclose(plane.sum(),m.sum(),rtol=1e-12)
        z = np.abs(np.arange(n)+.5-n/2)-.5
        fraction = np.exp(-z*dx/h)*(-.5*np.expm1(-dx/h))
        np.testing.assert_allclose(fraction.sum(),1,atol=1e-12)
        rho += (scale*weight/dx**3)*plane[:,:,None]*fraction
    expected = gas_weight*gas_source[2].sum()+ml*star_source[2].sum()
    np.testing.assert_allclose(rho.sum()*dx**3,expected*scale,rtol=1e-11)
    return rho

def solve(n,dx,H,ml):
    rho = volume(n,dx,H,ml)
    forces = discrete_reference(rho,dx,A0_CGS/1e-8)
    return sample(forces,n,dx)

def sample(forces,n,dx):
    samples = []
    for f in forces:
        assert np.isfinite(f).all()
        layer = f[:2,:,:,n//2-1:n//2+1].mean(axis=3)
        uv = (points/dx+n/2-.5).T
        xy = np.stack([map_coordinates(a,uv,order=1) for a in layer],axis=-1)
        samples.append(-np.sum(xy.reshape(len(r),2,11,2)*rays,axis=-1))
    return np.stack(samples)

def bend(a):
    # Odd under side exchange, and zero on a constant frame vector.
    d = (a[:,0]-a[:,1])/2
    return d[2:5]-.5*(d[:3]+d[4:])

def rms(a):
    return np.sqrt(np.mean(a*a))

test = np.arange(7)[:,None,None]**2+rays@np.array([1.,-2.])
np.testing.assert_allclose(bend(test),0,atol=1e-13)
if __name__ == '__main__':
    bank = {}
    summary,details = [],[]
    with np.load(src/'hgz_1762299/forces.npz') as direct:
        for H in (8,4):
            ml = .6
            g,s = direct[f'0.5_tan_1_25p5_0.2_{H}_isolated']
            reference = g+ml*s
            results = {}
            for mesh,n,dx in [('base',288,4),('wide',576,4),('fine',576,2)]:
                print(H,mesh,flush=True)
                a,q = solve(n,dx,H,ml)
                assert min(a.min(),q.min())>0
                residual = bend(q-a)
                results[mesh] = residual
                bank[f'{mesh}_{H}'] = np.stack([a,q])
                details.append(dict(height=H,mesh=mesh,n=n,dx=dx,
                                    newton_rel=rms(a-reference)/rms(reference),
                                    newton_bend_err=rms(bend(a-reference)),
                                    newton_bend=rms(bend(a)),qumond_bend=rms(bend(q)),
                                    residual=rms(residual),max_abs=np.max(abs(residual))))
            b,w,f = (results[k] for k in ('base','wide','fine'))
            for i,mid in enumerate((72,88,104)):
                summary.append(dict(height=H,mid=mid,fine=rms(f[i]),box=rms(w[i]-b[i]),
                                    resolution=rms(f[i]-b[i]),same_sign=int(np.sum((b[i]*f[i]>0)&(w[i]*f[i]>0)))))
    save('summary.csv',summary)
    save('cases.csv',details)
    np.savez('forces.npz',r=r,rays=rays,**bank)
