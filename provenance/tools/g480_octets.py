"""Resolve the L10-L9 gravity difference into local lattice patterns."""
from pathlib import Path
import sys
import numpy as np
from g480_force import read
from g480_bands import bands
from rar_dwarf_rank import write

# The first three nonconstant Walsh modes are unit-offset Cartesian gradients.
X = 2*np.indices((2,2,2))[::-1].reshape(3,8).T-1
x,y,z = X.T
W = np.column_stack([X,x*y,x*z,y*z,x*y*z])


def split(field):
    f = field.reshape(-1,2,2,2,2,2,2,3).transpose(0,1,3,5,2,4,6,7).reshape(-1,8,3)
    c = W.T @ f / 8
    g = c[:,:3]
    trace = np.trace(g,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3
    skew = (g-g.transpose(0,2,1))/2
    parts = dict(trace=trace,shear=g-trace-skew,skew=skew,pairs=c[:,3:6],triple=c[:,6:])
    np.testing.assert_allclose(8*sum((p*p).sum() for p in parts.values()),
                               (bands(field)[2]**2).sum(),rtol=1e-11,atol=1e-22)
    return parts


def check():
    np.testing.assert_array_equal(W.T@W,8*np.eye(7))
    a,b,c = 2*(np.indices((4,4,4))[::-1].reshape(3,64)%2)-1
    xx = np.stack([a,b,c],axis=1)
    for name,f in zip(('trace','shear','skew','pairs','triple'),
                      (xx,xx*[1,-1,0],xx[:,[1,0,2]]*[1,-1,0],
                       (a*b)[:,None]*[0,1,0],(a*b*c)[:,None]*[0,0,1])):
        p = split(f[None]+17)
        np.testing.assert_allclose(8*np.sum(p[name]**2),np.sum(f*f))


def main(labels,low,high):
    a,b = read(low,11),read(high,12)
    with np.load(labels) as data:
        v,i = data['virial_votes'],data['inner_votes']
    rows = []
    for key,take in dict(virial_all=v==5,inner_any=i>0,full=v>=0).items():
        g = split(a[take,:,3:6])
        d = split(b[take,:,3:6]-a[take,:,3:6])
        u = split(b[take,:,7:]-a[take,:,7:])
        norm = lambda p: sum((q*q).sum() for q in p.values())
        ref,delta = norm(g),norm(d)
        for name,p in d.items():
            base = np.sum(g[name]**2)
            power = np.sum(p**2)
            rows.append(dict(region=key,mode=name,octets=len(p),
                             reference_fraction=base/ref,change_fraction=power/delta,
                             relative_rms=np.sqrt(power/base),band_rms=np.sqrt(delta/ref),
                             velocity_alignment=(p*u[name]).sum()/np.sqrt(power*np.sum(u[name]**2))))
    write(Path('octets.csv'),rows)


if __name__=='__main__':
    check()
    if sys.argv[1:]!=['--test']:
        main(*map(Path,sys.argv[1:]))
