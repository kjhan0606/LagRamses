"""Move only the ring aperture in fixed QUMOND solutions."""
from pathlib import Path
import sys
import numpy as np
from rar_relative_angle import (root, read, sources, volume, sample, write_table,
                                A0_CGS, KPC_CM, UNITS_TIME_S, M_PER_KPC)
from analyze_qumond_spherical_reference import (discrete_phantom_density,
                                               fourth_order_force, periodic_poisson)
from scipy.ndimage import map_coordinates

src,light,out,base = map(Path,sys.argv[1:])
out.mkdir()
length = 32*KPC_CM
dx = 1/256
a0 = A0_CGS*UNITS_TIME_S**2/length
phi = np.arange(64)*2*np.pi/64
c,s = np.cos(phi),np.sin(phi)
rows,profiles = [],[]

def centroid(m):
    assert m.shape==(512,512)
    u = (np.arange(512)-255.5)*.0625
    return m.sum(0)@u/m.sum(),m.sum(1)@u/m.sum()

def measure(q,r,x,y):
    xi = 127.5+8*(x+r[:,None]*c)
    yi = 127.5+8*(y+r[:,None]*s)
    xyz = [xi,yi,np.full_like(xi,127.5)]
    assert np.max(np.abs(np.array(xyz)-127.5))<127
    gx,gy = (map_coordinates(q[k],xyz,order=1) for k in (0,1))
    return -(gx*c+gy*s).mean(1)*length/(100*UNITS_TIME_S**2)

for i,(gal,name,r,stars,gas,ref) in enumerate(sources(src,light,256)):
    table = read(base/f'rar_angle_efe_1755896_{i}/products/rings.csv')
    r = r[r>=1]
    centres = dict(origin=(0,0),stars=centroid(stars),gas=centroid(gas),
                   total=centroid(stars+gas),px=(.125,0),mx=(-.125,0),py=(0,.125),my=(0,-.125))
    density = volume(stars,gas,32,256)
    g = fourth_order_force(periodic_poisson(density,dx),dx)
    for k,axis in enumerate('xy'):
        pair = []
        for label,sign in [('p',1),('m',-1)]:
            ext = sign*np.eye(3)[k]*10**-2.194*a0
            pd = discrete_phantom_density(g,dx,a0,ext)
            q = fourth_order_force(periodic_poisson(density+pd,dx),dx)
            v = np.array([measure(q,r,*xy) for xy in centres.values()])
            del pd,q
            assert np.isfinite(v).all() and v.min()>0
            old = [t for t in table if t['tag']=='high' and t['axis']==label+axis]
            np.testing.assert_array_equal(r,[float(t['r']) for t in old])
            np.testing.assert_allclose(v[0],[float(t['q']) for t in old],rtol=1e-10,atol=1e-24)
            pair.append(v)
        plus,minus = pair
        odd = .5*np.log10(plus/minus)
        dv = np.sqrt(r*M_PER_KPC)/1000*(np.sqrt(plus)-np.sqrt(minus))
        for j,(centre,(x,y)) in enumerate(centres.items()):
            key = dict(galaxy=gal,gas=name,axis=axis,centre=centre,x_kpc=x,y_kpc=y)
            a = odd[j]
            bend = 2*(a[1]-np.interp(r[1],r[::2],a[::2])) if len(r)==3 else ''
            rows.append(dict(**key,rms_odd=np.sqrt(np.mean(a*a)),peak_kms=max(abs(dv[j])),
                             shift_kms=max(abs(dv[j]-dv[0])),projection=a@odd[0]/(odd[0]@odd[0]),
                             flips=int(sum(a*odd[0]<0)),bend_dex=bend))
            for m,rad in enumerate(r):
                profiles.append(dict(**key,r=rad,plus=plus[j,m],minus=minus[j,m],odd=a[m],dv=dv[j,m]))
    del g,density
assert len(rows)==64
write_table(out/'summary.csv',rows)
write_table(out/'rings.csv',profiles)
