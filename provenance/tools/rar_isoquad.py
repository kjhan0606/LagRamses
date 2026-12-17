"""Isolated axisymmetric QUMOND from the gradient projection in spherical modes.

Angles span the upper hemisphere of a reflection-symmetric source. Inward
and restoring accelerations are the positive derivatives of the potential.
Distances in kpc, acceleration in 10^-11 m/s^2, log radius in natural units.
"""
import csv
import json
import os
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.signal import lfilter
from scipy.special import roots_legendre

A0 = 12.


def basis(mu, lmax):
    # Angular basis for the scalar potential and its theta derivative.
    assert lmax % 2 == 0 and np.all((mu>=0.) & (mu<1.))
    full = np.polynomial.legendre.legvander(mu,lmax)
    p = np.ascontiguousarray(full[:,::2])
    dp = np.zeros_like(p)
    dp[:,1:] = np.arange(2,lmax+1,2)*(mu[:,None]*p[:,1:]-full[:,1::2])/np.sqrt(1.-mu[:,None]**2)
    return p,dp


def kernel(data, rates, ds):
    # Causal exponential convolution, integrating the piecewise-linear
    # interpolant on each log-radius panel. Treat the outer half in reverse.
    node,weight = roots_legendre(12)
    x = (node+1.)/2.
    w = np.exp(-rates[:,None]*ds*x)*(weight*ds/2.)
    a, b = w@(1.-x), w@x
    scale = np.exp(-rates*ds)
    assert rates.min() > 0 and rates.max()*ds < 3.
    out = np.zeros_like(data)
    for i in range(len(data)):
        rhs = a[i]*data[i,1:] + b[i]*data[i,:-1]
        out[i,1:] = lfilter([1.], [1., -scale[i]], rhs)
    return out


def poisson(source, ell, ds):
    # source = r * 4 pi G rho_l. The monopole outer shells exert no force.
    a = kernel(source,ell+2,ds)
    b = np.zeros_like(a)
    b[1:] = kernel(source[1:,::-1],ell[1:]-1,ds)[:,::-1]
    j = ell[:,None]
    return ((j+1)*a-j*b)/(2*j+1), -(a+b)/(2*j+1)


def project(u,v,ell,ds):
    # Solve Delta Phi = div U with U = u P_l e_r + v d_theta P_l e_theta.
    # The isolated monopole gradient equals u_0, even when Phi ~ ln r.
    j = ell[1:,None]
    a = kernel(u[1:]+(j+1)*v[1:],ell[1:]+2,ds)
    b = kernel((u[1:]-j*v[1:])[:,::-1],ell[1:]-1,ds)[:,::-1]
    radial,angular = u.copy(), np.zeros_like(u)
    radial[1:] -= j*(j+1)*(a+b)/(2*j+1)
    angular[1:] = (j*a-(j+1)*b)/(2*j+1)
    return radial,angular


class Sphere:
    def __init__(self,lmax,nmu,perlog,span=(-8,6)):
        self.ell = np.arange(0,lmax+1,2)
        self.ds = 1./perlog
        self.s = np.arange(span[0]*perlog,span[1]*perlog+1)/perlog
        self.r = np.exp(self.s)
        nodes,weights = roots_legendre(nmu)
        self.mu = (nodes+1.)/2.
        self.sine = np.sqrt(1.-self.mu**2)
        self.p,self.dp = basis(self.mu,lmax)
        self.wp = ((self.ell*2+1)*self.p*(weights[:,None]/2.)).T.copy()
        self.wdp = np.zeros_like(self.wp)
        self.wdp[1:] = (self.dp[:,1:]*(weights[:,None]/2.)*
                         ((2*self.ell[1:]+1)/(self.ell[1:]*(self.ell[1:]+1)))).T
        ident = np.eye(len(self.ell))
        np.testing.assert_allclose(self.wp@self.p,ident,atol=1.e-8,rtol=0.)
        np.testing.assert_allclose(self.wdp[1:]@self.dp,ident[1:],atol=1.e-8,rtol=0.)

    def chunks(self):
        for i in range(0,len(self.r),1024):
            yield slice(i,min(i+1024,len(self.r)))

    def newton(self,src):
        # src(R,z) returns 4 pi G rho in acceleration per kpc.
        rho = np.empty((len(self.ell),len(self.r)))
        for x in self.chunks():
            r = self.r[x]
            rho[:,x] = self.wp @ src(self.sine[:,None]*r,self.mu[:,None]*r)*r
        return poisson(rho,self.ell,self.ds)

    def excess(self,bar=None,kuzmin=False):
        u = np.empty((len(self.ell),len(self.r)))
        v = np.empty_like(u)
        for x in self.chunks():
            if kuzmin:
                # Analytic sheet GM=b=1, upper side. The even extension
                # changes the sign of the polar component below the disc.
                r = self.r[x]
                d = r*r+1.+2.*self.mu[:,None]*r
                gr = (r+self.mu[:,None])/d**1.5
                gt = -self.sine[:,None]/d**1.5
            else:
                gr = self.p @ bar[0][:,x]
                gt = self.dp @ bar[1][:,x]
            g = np.hypot(gr,gt)
            assert g.min() > 0. and np.isfinite(g).all()
            boost = A0/(g*(.5+np.sqrt(.25+A0/g)))
            u[:,x] = self.wp @ (gr*boost)
            v[:,x] = self.wdp @ (gt*boost)
        return project(u,v,self.ell,self.ds)

    def force(self,c,R,z):
        r = np.hypot(R,z)
        p,dp = basis(z/r,self.ell[-1])
        x = np.log(r)
        assert x.min()>self.s[0] and x.max()<self.s[-1]
        def dot(mat,coef):
            arr = np.stack([np.interp(x,self.s,row) for row in coef])
            return np.sum(mat.T*arr,axis=0)
        gr,gt = dot(p,c[0]),dot(dp,c[1])
        return (R*gr+z*gt)/r,(z*gr-R*gt)/r


def check_projection():
    # Smooth compact test. The f mode has zero divergence. The g mode
    # equals grad(r g P_l). Verify the sum against g and grad(r g).
    ell = np.array([0,2,4,8])
    errors = []
    for steps in (256,512,1024):
        s = np.arange(-3*steps,3*steps+1)/steps
        x = np.maximum(0.,1.-s*s/4.)
        g = x**6
        dg = -3*s*x**5
        f = s*x**7
        df = x**7-3.5*s**2*x**6
        u = np.broadcast_to(g+dg,(len(ell),len(s))).copy()
        v = np.broadcast_to(g,(len(ell),len(s))).copy()
        v[0] = 0.
        for j,l in enumerate(ell[1:],1):
            u[j] += l*(l+1)*f
            v[j] += 2.*f+df
        ur,vt = project(u,v,ell,1./steps)
        errors.append(max(np.max(abs(ur-(g+dg))),np.max(abs(vt[1:]-g))))
    print("Mixed solenoidal and gradient errors",errors,flush=True)
    assert errors[-1]<2.e-5 and errors[-2]>3.5*errors[-1] and errors[0]>3.5*errors[1]


def test_axis(S,R,z):
    def source(a,b):
        def density(x,y):
            h = np.hypot(y,b)
            return b*b*(a*x*x+(a+3*h)*(a+h)**2)/(h**3*(x*x+(a+h)**2)**2.5)
        return density
    errors = {}
    for a,b in [(0.,1.),(1.,.4)]:
        field = S.newton(source(a,b))
        g = np.array(S.force(field,R,z))
        h = np.hypot(z,b)
        d = np.hypot(R,a+h)
        true = np.array([R,z*(a+h)/h])/d**3
        key = "sphere" if a==0. else "flat"
        errors[key] = np.max(np.linalg.norm(g-true,axis=0)/np.linalg.norm(true,axis=0))
        if not a:
            h = S.excess(field)
            y = np.array(S.force(h,R,z))
            ans = true*(np.sqrt(.25+A0/np.linalg.norm(true,axis=0))-.5)
            errors["sphere_extra"] = np.max(np.linalg.norm(y-ans,axis=0)/np.linalg.norm(ans,axis=0))
    # Exact Kuzmin simple-function excess outside the razor-thin sheet.
    d = np.hypot(R,z+1.)
    ans = np.array([R,z+1.])/d**3*(np.sqrt(.25+A0*d*d)-.5)
    v = np.array(S.force(S.excess(kuzmin=True),R,z))
    errors["sheet_extra"] = np.max(np.linalg.norm(v-ans,axis=0)/np.linalg.norm(ans,axis=0))
    print("Analytic vector tests at all selected points",len(R),S.ell[-1],errors,flush=True)
    assert errors["sphere"]<1.e-4 and errors["sphere_extra"]<1.e-4
    return errors


def points():
    with Path("selected.csv").open() as f:
        cases = [x for x in csv.DictReader(f) if x["gas"]=="independent" and x["selection"] in ("previous","coarse")]
    assert len(cases)==9
    tags = ["old" if x["selection"]=="previous" else x["floor"] for x in cases]
    return tags, np.array([float(x[k]) for x in cases for k in ("RP","RQ")]), np.array(
        [float(x[k]) for x in cases for k in ("zP","zQ")])


def input_disc():
    root = Path("provenance/results")
    d = root/"rar_ngc2403_fr02_recovery_20261108/gate512"
    c = json.loads((d/"source_contract.json").read_text())
    star, gas = [np.loadtxt(d/p,skiprows=1) for p in ("star_profile_code.dat","hi_profile_code.dat")]
    meta = json.loads((root/"rar_direction_1760527/rays/snapshots.json").read_text())
    t = meta["newtonian05"]["unit_time_s"]
    code = c["unit_length_cm"]/(100.*t*t)*1.e11
    assert abs(c["unit_length_cm"]/3.0856775814913673e21-64.) < 1.e-12
    assert abs(c["star_exp_scaleheight_code"]*64.-c["stellar_scaleheight_kpc"])<1.e-10
    assert c["stellar_mass_to_light"]==.5 and c["gas_helium_factor"]==1.33

    def make(h,m,star_height=None):
        sh = c["stellar_scaleheight_kpc"] if star_height is None else star_height

        def source(R,z):
            sr = np.interp(R/64.,*star.T,right=0.)*(m/.5)
            gr = np.interp(R/64.,*gas.T)
            edge = c["gas_taper_end_kpc"]
            gr *= np.clip((edge-R)/(edge-c["gas_taper_start_kpc"]),0.,1.)
            # Surface densities in code units. Vertical profiles in inverse
            # kpc convert 4 pi G rho to acceleration per physical kpc.
            return 2.*np.pi*code*(sr*np.exp(-z/sh)/sh+gr*np.exp(-z/h)/h)
        return source
    return make


def write(name,rows):
    with Path(name+".csv").open("x") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    if not __debug__ or "SLURM_JOB_ID" not in os.environ:
        raise RuntimeError("Use a Slurm job with assertions")
    tags,R,z = points()
    check_projection()
    jobs = [(128,192,512,(-8,6)),(256,384,512,(-8,6)),(512,768,1024,(-8,6)),
            (256,384,1024,(-8,6)),(256,384,512,(-10,8))]
    make = input_disc()
    controls, rows = [], []
    for index,(l,n,t,span) in enumerate(jobs):
        print("Setting",index,l,n,t,span,flush=True)
        S = Sphere(l,n,t,span)
        test = test_axis(S,R,z)
        controls.append(dict(setting=index,lmax=l,nmu=n,perlog=t,start=span[0],stop=span[1],**test))
        if index==2:
            assert test["sheet_extra"]<.015 and test["flat"]<1.e-3
        for h,m in product((.1,.2,.4,.8),(.5,.7)):
            field = S.newton(make(h,m))
            extra = S.excess(field)
            br,bz = S.force(field,R,z)
            er,ez = S.force(extra,R,z)
            assert np.all(np.isfinite(br+bz+er+ez)) and bz.min()>0. and (ez+bz).min()>0.
            for i in range(len(R)):
                rows.append(dict(setting=index,h=h,ml=m,tag=tags[i//2],position="PQ"[i%2],
                                 R=R[i],z=z[i],NR=br[i],NZ=bz[i],QR=br[i]+er[i],QZ=bz[i]+ez[i]))
            print("disc",index,h,m,"q0=0.4 vertical forces", (bz+ez)[tags.index("0.4")*2:][:2],flush=True)
    write("controls",controls)
    write("isolated",rows)
    print("Checked",len(controls),"settings and",len(rows),"force entries")


if __name__=="__main__":
    main()
