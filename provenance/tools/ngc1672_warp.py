"""Tilted-ring source geometry and acceleration sampling for NGC 1672."""
import numpy as np
from scipy.ndimage import map_coordinates

I0 = np.deg2rad(42.6)

def tilt(r_arcsec, amplitude_deg):
    """A smooth compact bump with zero slope at all three test radii."""
    u=(np.asarray(r_arcsec)-152.)/32.
    return np.deg2rad(amplitude_deg)*np.where(abs(u)<1.,.5*(1.+np.cos(np.pi*u)),0.)

def intrinsic_positions(flat, amplitude_deg):
    """Invert the sky projection to local tilted-ring coordinates."""
    flat=np.asarray(flat)
    if amplitude_deg==0:
        return flat.copy()
    sky_y=flat[1]*np.cos(I0)
    intrinsic_y=flat[1].copy()
    for _ in range(16):
        r=np.hypot(flat[0],intrinsic_y)
        intrinsic_y=sky_y/np.cos(I0+tilt(r,amplitude_deg))
    r=np.hypot(flat[0],intrinsic_y)
    alpha=tilt(r,amplitude_deg)
    np.testing.assert_allclose(intrinsic_y*np.cos(I0+alpha),sky_y,atol=1e-9,rtol=1e-12)
    return np.stack((flat[0],intrinsic_y))

def warped_positions(flat, amplitude_deg):
    """Return Cartesian (x,y) on the warped surface in the reference frame."""
    x,y = intrinsic_positions(flat,amplitude_deg)
    return np.stack((x,y*np.cos(tilt(np.hypot(x,y),amplitude_deg))))

def midplane_height(n, box_kpc, kpc_per_arcsec, amplitude_deg):
    axis=(np.arange(n)-(n-1)/2)*(box_kpc/n)
    x,y=np.meshgrid(axis,axis,indexing='ij',sparse=True)
    intrinsic_y=np.broadcast_to(y,(n,n)).copy()
    for _ in range(12):
        r=np.hypot(x,intrinsic_y)/kpc_per_arcsec
        intrinsic_y=y/np.cos(tilt(r,amplitude_deg))
    alpha=tilt(np.hypot(x,intrinsic_y)/kpc_per_arcsec,amplitude_deg)
    return intrinsic_y*np.sin(alpha)

def add_disc(rho,plane,height,box_kpc,kpc_per_arcsec,amplitude_deg,scale):
    """Deposit an exponential vertical density about the curved midplane."""
    n=len(plane)
    assert rho.shape==(n,n,n) and (plane>=0).all()
    dz=box_kpc/n
    midpoint=midplane_height(n,box_kpc,kpc_per_arcsec,amplitude_deg)
    def cdf(z):
        return np.where(z<0.,.5*np.exp(z/height),1.-.5*np.exp(-z/height))
    limit=float(abs(midpoint).max())+30*height+dz
    for k in range(n):
        z=(k-(n-1)/2)*dz
        if abs(z)>limit: continue
        weights=cdf((z+dz/2)-midpoint)-cdf((z-dz/2)-midpoint)
        rho[:,:,k]+=plane*weights*scale
    return midpoint

def sample_warp(force, radii_kpc, box_kpc, kpc_per_arcsec, amplitude_deg, unit):
    n=force.shape[1]
    assert force.shape==(3,n,n,n)
    phi=np.arange(64)*2*np.pi/64
    c,s=np.cos(phi)[None,:],np.sin(phi)[None,:]
    r=np.asarray(radii_kpc)[:,None]
    angle=tilt(r/kpc_per_arcsec,amplitude_deg)
    xyz=np.array(np.broadcast_arrays(r*c,r*s*np.cos(angle),r*s*np.sin(angle)))
    idx=(n-1)/2+xyz*n/box_kpc
    assert idx.min()>0 and idx.max()<n-1
    xyzforce=np.stack([map_coordinates(f,idx,order=1) for f in force])*unit
    radial=-(xyzforce[0]*c+xyzforce[1]*s*np.cos(angle)+xyzforce[2]*s*np.sin(angle))
    tangent=-xyzforce[0]*s+xyzforce[1]*c*np.cos(angle)+xyzforce[2]*c*np.sin(angle)
    return np.stack((radial,tangent))
