"""Transfer FIRE dark matter to NGC 5105 without fitting halo or disc parameters."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.special import ellipk, ellipe

G = 4.30091727003628e-6


def ring(r,a,z,eps):
    # Squared circular speed per G times unit mass, averaged over relative azimuth.
    s = (r+a)**2+z*z+eps*eps
    k2 = 4*r*a/s
    return (ellipk(k2)+(r*r-a*a-z*z-eps*eps)/((r-a)**2+z*z+eps*eps)*ellipe(k2))/(np.pi*np.sqrt(s))


def sphere(r,t,eps):
    u = np.hypot(r+t,eps)
    v = np.hypot(r-t,eps)
    return 2*r*((r+t)/u+(r-t)/v)/(u+v)**2


def check():
    phi = np.arange(65536)*2*np.pi/65536
    ct = np.cos(phi)
    for r,a,z in [(9.,8.99,.025),(3.,12.,.1),(12.,3.,0.),(11.,0.,9.)]:
        eps = .12
        direct = (r*(r-a*ct)/(r*r+a*a+z*z+eps**2-2*r*a*ct)**1.5).mean()
        np.testing.assert_allclose(ring(r,a,z,eps),direct,rtol=2.e-10,atol=1.e-12)
        dr = 1.e-4
        def pot(x):
            return -2/(np.hypot(x+a,eps)+np.hypot(x-a,eps))
        deriv = r*(pot(r-2*dr)-8*pot(r-dr)+8*pot(r+dr)-pot(r+2*dr))/(12*dr)
        np.testing.assert_allclose(sphere(r,a,eps),deriv,rtol=1.e-6,atol=1.e-10)
    print("Ring quadrature and spherical derivative verified",flush=True)


def flatten(r,source,step,outer,eps,coarse=False):
    if coarse:
        source = source.reshape(len(source)//2,2,len(source)//2,2).sum(axis=(1,3))
        step *= 2
    i,j = np.nonzero(source)
    a,z = (i+.5)*step,(j+.5)*step
    t = np.hypot(a,z)
    ok = t<outer
    w = source[i,j][ok]*G
    a,z,t = a[ok],z[ok],t[ok]
    return np.array([(ring(x,a,z,eps)-sphere(x,t,eps))@w for x in r])


def write(name,rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


