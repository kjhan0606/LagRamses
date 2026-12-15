"""Matched off-centre apertures in a fixed 32 kpc cube."""
import numpy as np
from scipy.ndimage import map_coordinates
from ddo133_field import dm_v2, KPC_CM, M_PER_KPC, UNITS_TIME_S

def centroid(m):
    assert m.shape == (512,512)
    u = (np.arange(512)-255.5)*.0625
    return m.sum(0)@u/m.sum(), m.sum(1)@u/m.sum()


def measure(g,q,halo,r,x,y,nphi):
    n = len(g[0])
    angle = 2*np.pi*np.arange(nphi)/nphi
    c,s = np.cos(angle),np.sin(angle)
    X,Y = x+r[:,None]*c,y+r[:,None]*s
    R = np.hypot(X,Y)
    assert R.min()>0 and R.max()<15
    o = (n-1)/2
    coords = [o+n*X/32,o+n*Y/32,np.full_like(X,o)]
    def project(field):
        gx,gy = [map_coordinates(field[k],coords,order=1) for k in (0,1)]
        return -(gx*c+gy*s).mean(1)*32*KPC_CM/(100*UNITS_TIME_S**2)
    # The halo points at the original origin. Only the ring moves.
    extra = dm_v2(R,*halo)*1e6/(R*M_PER_KPC)*(X*c+Y*s)/R
    bar = project(g)
    acc = np.array([bar,project(q),bar+extra.mean(1)])
    assert np.isfinite(acc).all() and acc.min()>0
    return acc


def bend(r,a):
    w = np.diff(r)[:-1]/(r[2:]-r[:-2])
    return a[...,1:-1]-a[...,:-2]*(1-w)-a[...,2:]*w
