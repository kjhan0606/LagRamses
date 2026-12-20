"""How much radial force can a single projected velocity field recover?"""
import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter
sys.path.insert(0, ".")
from native import SI, frame, unit, write
from regular import measure


def read(label):
    with open(label+".csv") as f:
        return list(csv.DictReader(f))


def rms(a):
    return np.sqrt(np.mean(a*a))


def kernel(r,b):
    u = (r[None,:]-radii[:,None])/b
    k = np.maximum(1.-u*u,0.)
    return k**3,2*k**3-6*k**2*u*r[None,:]/b


def check_window():
    # Exact compact integral of -R d(Sigma sigma^2)/dR for a linear pressure law.
    p,w = np.polynomial.legendre.leggauss(128)
    for b in (1.,1.5,2.):
        for j in range(6):
            r = radii[j]+b*p
            F,D = kernel(r,b)
            for slope in (0.,-4.,3.):
                sigma = 100.+slope*r
                np.testing.assert_allclose(D[j]@(r*w*sigma),F[j]@(-slope*r**2*w),atol=1.e-8,rtol=0.)


radii = np.arange(7.25,10.,.5)
check_window()
host = sys.argv[1]
with np.load("cells.npz",allow_pickle=False) as data:
    gas = data["gas"]
energy = np.load("energy.npy",allow_pickle=False)
assert energy.shape==(len(gas),) and np.isfinite(energy).all() and energy.min()>0
normal = frame(gas,10.)
first = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
fields = [t for t in read("profile") if t.get("halo",host)==host and int(t["n"])==512]
nodes = np.arange(1,161)/8
np.testing.assert_array_equal([float(t.get("R",t.get("radius"))) for t in fields],nodes)
laws = ("total","Q")
curves = [np.sqrt(np.array([float(t[k]) for t in fields])*nodes/SI) for k in laws]
old = read("rotation")
n,dx = 440,.1
s,c = np.sin(np.pi/3),np.cos(np.pi/3)
axis = (np.arange(n)-(n-1)/2)*dx
rp = np.hypot(axis[:,None],axis[None,:]/c)
use = (rp>=.5)&(rp<12.)
r = rp[use]
f = (s*axis[:,None]/rp)[use]
bins = np.floor(2*r).astype(int)-1
assert bins.max()==22
centres = np.arange(.75,12.,.5)
check = r<10.5
ix = np.searchsorted(centres,radii)
w = gas[:,3]*gas[:,7]
records,profile = [],[]
for angle in range(0,360,45):
    a = np.radians(angle)
    X = np.cos(a)*first+np.sin(a)*np.cross(normal,first)
    Y = np.cross(normal,X)
    p = gas[:,:3]
    u = p@X
    R = np.hypot(u,p@Y)
    i,j = [np.floor(t/dx+n/2).astype(int) for t in (u,p@(c*Y-s*normal))]
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<n
    def image(t):
        return np.bincount(i*n+j,weights=w*t,minlength=n*n).reshape(n,n)
    los = gas[:,4:7]@(s*Y+c*normal)
    L,Q = [s*u*np.interp(R,np.r_[0.,nodes],np.r_[0.,v])/np.maximum(R,1.e-12) for v in curves]
    # Variance proxy p/rho assumes a monatomic gas. No spectral noise.
    imgs = np.stack([image(t) for t in (1.,los,los**2,energy*2/3,L,L*L,Q,Q*Q)])
    for beam in (1,2):
        intens,mu,m2,th,l,l2,q,q2 = gaussian_filter(imgs,(0.,beam/.2354820045,beam/.2354820045),
                                                   mode="constant",truncate=4.)[:,use]
        info,_,_,supported,original,_ = measure(bins[check],f[check],intens[check],mu[check],l[check])
        def add(a):
            return np.bincount(bins,weights=a,minlength=len(centres))
        norm = add(intens*f*f)
        def fit(a):
            return np.divide(add(a*f),norm,out=np.zeros_like(norm),where=norm>0)
        def scatter(moment,second):
            # Intensity times line variance. Do not include centroid residuals.
            term = np.divide(moment**2,intens,out=np.zeros_like(moment),where=intens>0)
            d = second-term
            assert d.min()>=-1.e-10*second.max()
            return np.maximum(d,0.)
        v,vl,vq = fit(mu),fit(l),fit(q)
        np.testing.assert_allclose(v[:20],original,atol=1.e-8,rtol=0.)
        ref = [t for t in old if t["host"]==host and int(t["angle"])==angle and int(t["beam"])==beam]
        assert len(ref)==6 and info["regular"]==int(ref[0]["regular"])
        for k,a0 in zip(("gas","total","Q"),(v*info["direction"],vl,vq)):
            np.testing.assert_allclose(a0[ix],[float(t[k]) for t in ref],atol=1.e-7,rtol=0.)
        var = scatter(mu,m2)
        thermal = th
        blurL,blurQ = scatter(l,l2),scatter(q,q2)
        for b in (1.,1.5,2.):
            F,D = kernel(r,b)
            mass = F@intens
            assert mass.min()>0
            def average(x):
                return F@(intens*x[bins])/mass
            base = average(v*v)
            aL,aQ = average(vl*vl),average(vq*vq)
            # Discrete quadrature weights use individual sky pixels.
            kin,hot,smearL,smearQ = [D@x/mass for x in (var,thermal,blurL,blurQ)]
            methods = {"rotation":base,"kinematic":base+kin,"thermal":base+kin+hot,
                       "known_total_blur":base+kin+hot-smearL,"known_Q_blur":base+kin+hot-smearQ}
            tag = dict(host=host,angle=angle,beam=beam,width=b,regular=info["regular"],
                       valid=int(ref[0]["valid"]),strict=info["strict"],loose=info["loose"],
                       supported=int(supported[ix].sum()),positive=int((v[ix]*info["direction"]>0).all()),
                       residual=info["residual"])
            for k,estimate in methods.items():
                records.append(dict(**tag,method=k,force=rms(aL),gap=rms(aQ-aL),err_total=rms(estimate-aL),
                                    err_Q=rms(estimate-aQ),relative=rms(estimate-aL)/rms(aL),
                                    nearer_total=int(rms(estimate-aL)<rms(estimate-aQ)),
                                    negative=int(sum(estimate<=0)),blur_total=rms(smearL),blur_Q=rms(smearQ)))
            if b==1.5:
                for j0,r0 in enumerate(radii):
                    profile.append(dict(**tag,r=r0,total=aL[j0],Q=aQ[j0],rotation=base[j0],kin=kin[j0],
                                        thermal_term=hot[j0],smear_total=smearL[j0],smear_Q=smearQ[j0]))
assert len(records)==240 and len(profile)==96
write("views",records)
write("profiles",profile)
print("FIRE_PROJECTED_SUPPORT_VERIFIED")
