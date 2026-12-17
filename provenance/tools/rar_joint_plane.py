"""Test a vertical excess against the radial excess in the disc plane.

The window centres are fixed to previous Paper III tests. The halo
class consists of positive aligned ellipsoid mixtures, as in rar_vwindow.
Acceleration coefficients are in 10^-11 m/s² per kpc.
"""
import json
import os
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

from rar_isoquad import A0, Sphere, input_disc, points, write
from rar_vwindow import average_operator


def cap(q):
    """Sharp supremum over component shapes a=1, b->0, c>=q."""
    assert 0. < q <= 1.
    def integrate(axis):
        return quad(lambda x: 1. / ((axis*axis+x*x)
                    * np.hypot(1., x)*np.hypot(q, x)),
                    0., np.inf, epsabs=1.e-10, epsrel=1.e-10)[0]
    return integrate(q)/integrate(1.)


def test_cap():
    ratios = [cap(q) for q in (.2, .3, .4, .5, .6, .7, .8, .9, 1.)]
    assert np.all(np.diff(ratios) < 0.)
    np.testing.assert_allclose(ratios[-1],1.,atol=1.e-12)
    rng = np.random.default_rng(752)
    worst = 0.
    for _ in range(300):
        q = rng.uniform(.2,1.)
        b = rng.uniform(.01,1.)
        c = rng.uniform(q,1.5)
        lower = rng.uniform(0.,4.)
        def coefficient(axis,tmin):
            return quad(lambda t: 1./((axis*axis+t)
                        * np.sqrt((1.+t)*(b*b+t)*(c*c+t))),
                        tmin,np.inf,epsabs=1.e-10)[0]
        # Radial coefficient at the midplane has a no-larger lower limit.
        phi = rng.uniform(0.,2.*np.pi)
        radial = (np.cos(phi)**2*coefficient(1.,lower/2.)
                  + np.sin(phi)**2*coefficient(b,lower/2.))
        worst = max(worst,coefficient(c,lower)/radial/cap(q))
    assert worst <= 1.+1.e-10
    print("Maximum sampled ratio to sharp cap",worst,flush=True)
    print("Axis ratios and caps",ratios,flush=True)


def radial_operator(S,R,width,order):
    if width == 0.:
        x,w = np.zeros(1),np.ones(1)
    else:
        x,w = roots_legendre(order)
        x *= width/2.
        w /= 2.
    r = R+x
    assert r.min()>0.
    def evaluate(field):
        gr,gz = S.force(field,r,np.zeros_like(r))
        assert np.max(abs(gz))==0.
        return w@gr/R
    return evaluate


def main():
    if not __debug__ or "SLURM_JOB_ID" not in os.environ:
        raise RuntimeError("Use a Slurm compute job with assertions")
    test_cap()
    tags,R,z = points()
    positions = [i for tag in ("old","0.3","0.4","0.6")
                 for i in (2*tags.index(tag),2*tags.index(tag)+1)]
    make = input_disc()
    cfg = Path("provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json")
    height = json.loads(cfg.read_text())["stellar_scaleheight_kpc"]
    params = list(product((.8,.9,1.,1.1,1.2),(.1,.2,.4,.8),(.5,.6,.7)))
    caps = [(q,cap(q)) for q in (.2,.3,.4,.5,.6,.7,.8,.9,1.)]
    rows,summary = [],[]
    for l,n in ((256,384),(512,768)):
        S = Sphere(l,n,1024)
        radius = R[positions]
        zero = np.zeros_like(radius)
        plummer = S.newton(lambda r,h: 3./(1.+r*r+h*h)**2.5)
        true = radius/(1.+radius*radius)**1.5
        pr,pz = S.force(plummer,radius,zero)
        er,ez = S.force(S.excess(plummer),radius,zero)
        np.testing.assert_allclose(pr,true,rtol=1.e-4,atol=0.)
        np.testing.assert_allclose(er,true*(np.sqrt(.25+A0/true)-.5),rtol=1.e-4,atol=0.)
        assert np.all(pz==0.) and np.all(ez==0.)
        ops = {}
        for i in positions:
            for width,order in ((0.,1),(.5,16),(.5,32)):
                ops[i,width,order] = (radial_operator(S,R[i],width,order),
                                      average_operator(S,R[i],z[i],width,order))
        fields = {key: [] for key in ops}
        for fac,h,m in params:
            bar = S.newton(make(h,m,fac*height))
            extra = S.excess(bar)
            for key,(rad,vert) in ops.items():
                i,width,order = key
                B = np.array([rad(bar),vert(bar)/z[i]])
                T = B+np.array([rad(extra),vert(extra)/z[i]])
                assert np.all(np.isfinite(B+T)) and np.all(B>0.) and np.all(T>0.)
                fields[key].append([B,T])
                rows.append(dict(lmax=l,tag=tags[i//2],position="PQ"[i%2],R=R[i],z=z[i],
                                 width=width,order=order,star_height_factor=fac,h=h,ml=m,
                                 BR=B[0],BZ=B[1],TR=T[0],TZ=T[1]))
            if (h,m)==(.8,.7):
                print("Solved",l,fac,flush=True)
        for key,values in fields.items():
            i,width,order = key
            data = np.array(values)
            linear = data[:,0].reshape(-1,3,2)
            np.testing.assert_allclose(linear[:,0]+linear[:,2],2.*linear[:,1],rtol=0.,atol=2.e-10)
            B = data[[p[2]!=.6 for p in params],0]
            T = data[:,1]
            X,Y = (T[:,None,:]-B[None,:,:]).transpose(2,0,1)
            for q,C in caps:
                margin = Y-C*X
                tol = margin/(T[:,None,1]+C*T[:,None,0])
                frac = 0.
                if Y.min()>0. and X.min()>=0.:
                    frac = float(max(0.,np.min(margin/Y)))
                summary.append(dict(lmax=l,tag=tags[i//2],position="PQ"[i%2],R=R[i],z=z[i],
                                    width=width,order=order,q=q,cap=C,choices=X.size,
                                    min_X=X.min(),min_Y=Y.min(),min_margin=margin.min(),
                                    min_tolerance_pct=100.*max(0.,tol.min()),min_fraction=frac))
    write("fields",rows)
    write("bounds",summary)
    print("Completed",len(rows),"fields,",len(summary),"bounds")


if __name__ == "__main__":
    main()
