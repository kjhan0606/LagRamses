"""Compare observed H I brightness harmonics with the archived annular response family."""
from pathlib import Path
import sys
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.wcs import WCS
from astropy.io import fits
from scipy.ndimage import label
from scipy.spatial import cKDTree
from icgas import run,A,PHI,covariance,ROT,save
from ic5152 import ROOT,position,read,positions

def observation(folder,origin):
    im,h = fits.getdata(folder/'LVHIS078.na.mom0.fits',header=True)
    im = im.squeeze()
    w = WCS(h).celestial
    centres = dict(LVHIS=position(next(v for v in read(ROOT/'lvhis_1759922/screen.csv') if v['id']=='78')),
                   S4G=position(read(folder/'ic5152.csv')[0]))
    o = centres[origin]
    mask,_ = label(np.isfinite(im)&(im>0))
    core = mask[w.world_to_array_index(o)]
    assert core>0 and (mask==core).sum()==11276
    ideal = A[:,None,None]*np.stack([np.cos(PHI),np.sin(PHI)],axis=-1)
    en = ideal@np.linalg.inv(ROT).T
    sky = SkyCoord(en[:,:,0]*u.arcsec,en[:,:,1]*u.arcsec,frame=o.skyoffset_frame()).icrs
    j,i = w.world_to_array_index(sky)
    assert min(j.min(),i.min())>=0 and max(j.max(),i.max())<600
    # Use the actual pixel centres for the model, including pixel rounding.
    xy = positions(w.pixel_to_world(i.ravel(),j.ravel()),o,ROT).T.reshape(6,64,2)
    sel = mask[j,i]==core
    assert np.min(sel.sum(1))>=32
    return xy,sel,im[j,i].astype(float)

def projection(folder,a,n,xy):
    theta = np.arange(n)*2*np.pi/n
    nodes = a[:,None,None]*np.stack([np.cos(theta),np.sin(theta)],axis=-1)
    cov = covariance(folder)
    trans = np.linalg.inv(np.linalg.cholesky(cov)).T
    W = cKDTree(xy.reshape(-1,2)@trans).sparse_distance_matrix(
        cKDTree(nodes.reshape(-1,2)@trans),5.,output_type='coo_matrix')
    # Keep the Gaussian integral normalization, including flux lost at the two boundaries.
    area = np.repeat(a,n)*(a[1]-a[0])*2*np.pi/n
    W.data = np.exp(-.5*W.data**2)*area[W.col]/(2*np.pi*np.sqrt(np.linalg.det(cov)))
    W = W.tocsr()
    support = np.asarray(W.sum(axis=1)).reshape(6,64)
    assert support.min()>.9 and support.max()<1.01
    print('constant coverage',support.min(),support.max(),flush=True)
    return lambda den:(W@den.ravel()).reshape(6,64)

def main(folder,parent,ref,*,blocks=6):
    data = read(ref/'response.csv')
    case = data[0]
    origin = case['origin']
    number = int(origin=='S4G')+2*int(case['ml']=='0.7')
    step,pattern,res = [int(case[k]) for k in ('spacing','pattern','reservoir')]
    xy,mask,image = observation(folder,origin)
    a = np.arange(32.,337.,step)
    n = 512//step
    observe = projection(folder,a,n,xy)
    basis = []
    for k,sel in enumerate(mask):
        angles = np.arctan2(xy[k,sel,1],xy[k,sel,0])
        phase = angles[:,None]*np.arange(1,5)
        X = np.column_stack((np.ones(len(angles)),np.cos(phase),np.sin(phase)))
        print('ring',A[k],len(X),np.linalg.cond(X))
        assert np.linalg.cond(X)<10
        fit = np.linalg.pinv(X)
        np.testing.assert_allclose(fit@X,np.eye(9),atol=1e-10)
        basis.append(fit)
    def harmonics(im):
        z = np.array([mat@y[sel] for mat,y,sel in zip(basis,im,mask,strict=True)])
        assert np.isfinite(z).all() and np.all(z[:,0]>0)
        return (z[:,1:5]+1j*z[:,5:])/z[:,0,None]
    measured = harmonics(image)
    records,metrics = [],[]
    def hook(law,modes,myr,density):
        nonlocal initial
        z = harmonics(observe(density))
        if myr==0:
            initial = z.copy()
        for ring in range(6):
            for k in range(4):
                obs,model = measured[ring,k],z[ring,k]
                records.append(dict(law=law,modes=modes,myr=myr,arcsec=A[ring],m=k+1,
                                    pixels=mask[ring].sum(),obs_c=obs.real,obs_s=obs.imag,
                                    pred_c=model.real,pred_s=model.imag))
        for group,cols in [('odd',[0,2]),('even',[1,3]),('all',[0,1,2,3])]:
            b = (measured-initial)[:,cols]
            p = (z-initial)[:,cols]
            change = np.linalg.norm(p)/np.linalg.norm(b)
            error = np.linalg.norm(p-b)/np.linalg.norm(b)
            dot = np.vdot(b,p).real/np.linalg.norm(b)**2
            np.testing.assert_allclose(error**2,1+change**2-2*dot,atol=1e-12)
            metrics.append(dict(law=law,modes=modes,myr=myr,group=group,
                                amplitude=change,error=error,projection=dot))
    initial = None
    run(folder,parent,number,step,pattern,res,density_hook=hook,blocks=blocks)
    assert len(records)==24*(4*blocks+1) and len(metrics)==3*(4*blocks+1)
    save('harmonics.csv',records)
    save('metrics.csv',metrics)
    for name in ['checks.csv','response.csv','metrics.csv','harmonics.csv']:
        if blocks==6:
            if name in ('checks.csv','response.csv'):
                assert Path(name).read_bytes()==(ref/name).read_bytes(),name
        else:
            assert [r for r in read(name) if int(r['myr'])<=60]==read(ref/name),name

if __name__=='__main__':
    main(*map(Path,sys.argv[1:4]),blocks=int(sys.argv[4]) if len(sys.argv)>4 else 6)
