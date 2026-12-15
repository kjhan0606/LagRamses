"""Fixed halo and baryonic fields, with the same displaced apertures in both models."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from rar_relative_angle import (sources, volume, write_table, discrete_reference,
                                A0_CGS, KPC_CM, UNITS_TIME_S, M_PER_KPC)
from ddo133_field import halo_parameters, dm_v2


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


src,light,out = map(Path,sys.argv[1:])
out.mkdir()
details,summary = [],[]
for cells in (256,512):
    for gal,name,r,stars,gas,ref in sources(src,light,cells):
        print(cells,gal,name,flush=True)
        keep = r>=1
        r = r[keep]
        halo = halo_parameters(stars.sum(),0.,0.)
        centres = dict(origin=(0,0),stars=centroid(stars),gas=centroid(gas),
                       total=centroid(stars+gas),px=(.125,0),mx=(-.125,0),py=(0,.125),my=(0,-.125))
        g,q = discrete_reference(volume(stars,gas,32,cells),1/cells,A0_CGS*UNITS_TIME_S**2/(32*KPC_CM))
        for rays in (64,256,512):
            for centre,(x,y) in centres.items():
                a = measure(g,q,halo,r,x,y,rays)
                b = bend(r,np.log10(a))
                gap = b[1]-b[2]
                np.testing.assert_allclose(gap,bend(r,np.log10(a[1]/a[2])),atol=1e-14,rtol=0)
                if centre=='origin':
                    if rays==64:
                        np.testing.assert_allclose(a,ref[:,keep],rtol=2e-10,atol=1e-24)
                    original = gap.copy()
                key = dict(galaxy=gal,gas=name,cells=cells,rays=rays,centre=centre,x=x,y=y)
                summary.append(dict(**key,peak=max(abs(gap)),change=max(abs(gap-original)),
                                    flips=sum(gap*original<0),first=gap[0]))
                for j,rad in enumerate(r):
                    k = j-1
                    interior = 0<j<len(r)-1
                    details.append(dict(**key,r=rad,bar=a[0,j],qumond=a[1,j],nfw=a[2,j],
                                        q_bend=b[1,k] if interior else '',h_bend=b[2,k] if interior else '',
                                        gap=gap[k] if interior else ''))
        del g,q
assert len(summary)==192
write_table(out/'summary.csv',summary)
write_table(out/'rings.csv',details)
