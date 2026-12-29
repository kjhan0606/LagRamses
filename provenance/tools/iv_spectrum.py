"""Infer ring velocities given spectra and geometry only."""
import numpy as np
from scipy.ndimage import gaussian_filter

PITCH = 20./128
NPIX = 192
DV = 2.
CHANNEL = np.arange(-160.,161.,DV)
XY = (np.arange(NPIX)+.5-NPIX/2)*PITCH
R = np.arange(120,301,30)*4040*np.pi/648000.
ANGLES = (40,60,75)
BEAMS = (0.,.5,1.)


def infer(moment0, moment1, inclination, pa_deg=0.):
    """Rotate the assumed sky axes before deprojection and ring selection."""
    angle = np.radians(inclination)
    pa = np.radians(pa_deg)
    major,minor = np.meshgrid(XY,XY,indexing="ij")
    x = major*np.cos(pa)+minor*np.sin(pa)
    y = (minor*np.cos(pa)-major*np.sin(pa))/np.cos(angle)
    radius = np.hypot(x,y)
    rows = []
    for r in R:
        use = (abs(radius-r)<PITCH)&(moment0>0.)
        assert use.sum()>12
        w = moment0[use]
        s = np.sqrt(w/w.sum())
        a = np.column_stack([np.ones(len(s)),np.sin(angle)*x[use]/radius[use],
                             np.sin(angle)*y[use]/radius[use]])
        v = moment1[use]/w
        beta,_,rank,_ = np.linalg.lstsq(a*s[:,None],v*s,rcond=None)
        assert rank==3 and np.isfinite(beta).all()
        rows.append(dict(radius_kpc=r,vphi=beta[1],vr=beta[2],offset=beta[0],
                         residual_kms=np.linalg.norm((v-a@beta)*s),pixels=len(s)))
    return rows


def recover(cube, inc):
    assert cube.shape==(NPIX,NPIX,len(CHANNEL))
    # Convolution with a frequency independent beam commutes with the
    # two unnormalised moments when no signal mask is applied.
    a,b = cube.sum(axis=2),cube@CHANNEL
    data = {}
    for beam in BEAMS:
        sigma = beam/(PITCH*np.sqrt(8*np.log(2)))
        data[beam] = infer(gaussian_filter(a,sigma,mode="constant"),
                           gaussian_filter(b,sigma,mode="constant"),inc)
    return data


def check():
    for inc in ANGLES:
        angle = np.radians(inc)
        x,y = np.meshgrid(XY,XY/np.cos(angle),indexing="ij")
        v = 7.+np.sin(angle)*(39.*x-6.*y)/np.hypot(x,y)
        w = np.exp(-np.hypot(x,y)/2)
        for row in infer(w,w*v,inc):
            np.testing.assert_allclose([row[k] for k in ("offset","vphi","vr")],
                                       [7.,39.,-6.],atol=1.e-10,rtol=0)
