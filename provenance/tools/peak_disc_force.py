"""Read the two central planes of a flattened Gaussian AMR fixture."""
import csv,math
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator
from scipy.special import erf

box=100000/.6736
sigma=box/2**17
mass=9.27517e9
G=4.30091727e-6
radii=np.array([.6,1.,1.4,1.77,2.18,2.57])
def acceleration(x,q):
    t=x/sigma
    val,err=quad(lambda u:u*u*math.exp(-.5*(t*u)**2)/math.sqrt(1-(1-q*q)*u*u),0.,1.,epsabs=1e-13,epsrel=1e-12)
    assert err<1.e-11
    return G*mass/sigma**2*math.sqrt(2/math.pi)*t*val
t=radii/sigma
np.testing.assert_allclose([acceleration(x,1.) for x in radii],
    G*mass/radii**2*(erf(t/np.sqrt(2))-np.sqrt(2/np.pi)*t*np.exp(-.5*t*t)),rtol=1e-11)
ref=np.sqrt(radii*np.array([acceleration(x,.25) for x in radii]))
angle=2*np.pi*np.arange(128)/128
unit=np.stack((np.cos(angle),np.sin(angle)),axis=1)
coords=radii[:,None,None]*unit
with open('curves.tsv','x') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('level radius_kpc Newton_ref_kms Newton_kms QUMOND_kms Newton_fractional_error QUMOND_fractional_change QUMOND_speed_azimuth_rms_kms'.split())
    prior=None
    for lev in (19,20,21):
        a=np.loadtxt(f'plane{lev}.txt')
        assert np.isfinite(a).all()
        x,y,z=[np.unique(a[:,i]) for i in range(3)]
        assert len(z)==2 and len(x)*len(y)*len(z)==len(a)==len(np.unique(a[:,:3],axis=0))
        np.testing.assert_allclose(z,[-.5/2**lev,.5/2**lev])
        for axis in (x,y):
            np.testing.assert_allclose(np.diff(axis),2.**-lev)
        v=a[np.lexsort((a[:,2],a[:,1],a[:,0])),3:].reshape(len(x),len(y),2,2,2).mean(axis=2)
        grad=RegularGridInterpolator((x*box,y*box),v)(coords)
        radial=np.einsum('raij,aj->rai',grad,unit)*1.e8/box
        assert (radial>0).all()
        speed=np.sqrt(radial.mean(axis=1)*radii[:,None])
        az=np.sqrt(radial[:,:,1]*radii[:,None]).std(axis=1)
        for i,r in enumerate(radii):
            w.writerow([lev,r,ref[i],*speed[i],speed[i,0]/ref[i]-1,
                        '' if prior is None else speed[i,1]/prior[i,1]-1,az[i]])
        prior=speed
