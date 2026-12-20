"""Reconstruct the radial force without using the dark matter or QUMOND prediction."""
import csv
import sys
import numpy as np

sys.path.insert(0, ".")
from native import SI, frame, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def key(t):
    return t["tracer"],float(t["width"]),float(t["height"]),float(t["r"])


def array(rows,k):
    return np.array([float(t[k]) for t in rows])


def check(x,y):
    np.testing.assert_allclose(x,y,rtol=1.e-10,atol=1.e-8)


def rms(x):
    return np.sqrt(np.mean(x**2))


def window(x,b):
    k = np.maximum(1.-(x/b)**2,0.)
    return k**3,-6*x*k**2/b**2


def reconstruct(label,b,H,r):
    t = [history[j,(label,b,H,r)] for j in (600,599,598)]
    F,dF = window(R-r,b)
    Z,dZ = window(z,H)
    m = weights[label]
    mass = m@(F*Z)
    w = (m/mass)*(F*Z)
    wr = (m/mass)*(R*dF*Z)
    wz = (m/mass)*(R*F*dZ)
    mean = w@vp
    check([w.sum(),mass,mean,w@vr],[1.,*[float(t[0][k]) for k in ("mass","vp","vr")]])
    # Evaluate the time derivative of the integral before normalizing by mass.
    x = array(t,"t")
    assert x[2]<x[1]<x[0]==0.
    y = array(t,"moment")/mass
    check(y[0],w@(R*vr))
    short = (y[0]-y[1])/x[1]
    wide = (y[0]-y[2])/x[2]
    quad = (x[2]*short-x[1]*wide)/(x[2]-x[1])
    c = np.linalg.solve(np.stack([np.ones(3),x,x*x]),[0.,1.,0.])
    check(quad,-c@y)
    p = (2*w+wr)@thermal
    cp = w@((vp-mean)**2)
    cr = (w+wr)@(vr**2)
    cz = wz@(vr*vz)
    steady = mean**2+p+cp+cr+cz
    check(steady,w@(vp**2+vr**2+2*thermal)+wr@(vr**2+thermal)+cz)
    return dict(mass=mass,neff=1./(w@w),reff=w@R,vphi=mean,vr=w@vr,
                az_variance=cp,radial=cr,vertical_flux=cz,thermal=p,
                rotation=mean**2,pressure=mean**2+p,steady=steady,
                short=steady+short,wide=steady+wide,quad=steady+quad)


host = sys.argv[1]
with np.load("cells.npz",allow_pickle=False) as data:
    gas = data["gas"]
u = np.load("energy.npy",allow_pickle=False)
assert u.shape==(len(gas),) and np.isfinite(u).all() and u.min()>0
normal = frame(gas,10.)
pos = gas[:,:3]
height = pos@normal
plane = pos-height[:,None]*normal
radius = np.linalg.norm(plane,axis=1)
keep = (radius>5.)&(radius<12.)&(abs(height)<10.)
R,z = radius[keep],height[keep]
er = unit(plane[keep])
v = gas[keep,4:7]
vr = np.einsum("ij,ij->i",v,er)
vp = np.einsum("ij,ij->i",v,np.cross(normal,er))
vz = v@normal
thermal = u[keep]*(2./3.)
weights = {"all":gas[keep,3],"neutral_proxy":gas[keep,3]*gas[keep,7]}
tags = [(t,b,H,r) for t in weights for b in (1.,1.5,2.) for H in (3.,6.,10.) for r in np.arange(7.25,10.,.5)]
data = read("moments")
history = {(int(t["j"]),key(t)):t for t in data}
assert set(history)=={(j,k) for j in (600,599,598) for k in tags} and len(history)==len(data)
predictions = {k:reconstruct(*k) for k in tags}

# Only after the gas predictions are fixed read either gravity solution.
fields = read("fields")
assert all(t["host"]==host for t in fields)
truth = {(int(t["n"]),key(t)):t for t in fields}
assert set(truth)=={(n,k) for n in (512,384,256) for k in tags} and len(truth)==len(fields)
methods = ("rotation","pressure","steady","short","wide","quad")
if host=="m11h":
    pilot = {(int(t["n"]),key(t)):t for t in read("pilot")}
out,summary = [],[]
for (n,k),target in truth.items():
    tracer,b,H,r = k
    est = predictions[k]
    for field in ("mass","reff","neff"):
        check(est[field],float(target[field]))
    vals = {f:float(target[f]) for f in ("bar","total","Q")}
    if host=="m11h":
        old = pilot[n,k]
        check([vals["total"]-est[m] for m in ("steady","short","wide","quad")],
              [float(old[f]) for f in ("unclosed","after_short","after_wide","after_quad")])
    scales = {f:val*SI/est["reff"] for f,val in {**vals,**est}.items() if f in (*methods,*vals)}
    for f in vals:
        np.testing.assert_allclose(scales[f],float(target["g_"+f]),rtol=1.e-10,atol=1.e-23)
    out.append(dict(host=host,n=n,tracer=tracer,width=b,height=H,r=r,**est,**vals,
                    **{"g_"+f:y for f,y in scales.items()}))
write("accel",out)
for n in (512,384,256):
    for tracer in weights:
        for b in (1.,1.5,2.):
            for H in (3.,6.,10.):
                rows = [t for t in out if t["n"]==n and key(t)[:3]==(tracer,b,H)]
                rows.sort(key=lambda t:t["r"])
                np.testing.assert_array_equal(array(rows,"r"),np.arange(7.25,10.,.5))
                total,Q = array(rows,"total"),array(rows,"Q")
                d = Q-total
                assert rms(total)>0 and rms(d)>0
                for method in methods:
                    y = array(rows,method)
                    diff = y-total
                    along = (d@diff)/(d@d)
                    orthogonal = diff-along*d
                    check(rms(diff)**2,rms(orthogonal)**2+(along*rms(d))**2)
                    # Errors against both templates must yield the same ordering.
                    check((rms(diff)**2-rms(y-Q)**2)/rms(d)**2,2*along-1)
                    summary.append(dict(host=host,n=n,tracer=tracer,width=b,height=H,method=method,
                                        count_low=sum(t["neff"]<100 for t in rows),nonpositive=int(sum(y<=0)),
                                        retrograde=sum(t["vphi"]<0 for t in rows),force=rms(total),gap=rms(d),
                                        err_total=rms(diff),err_Q=rms(y-Q),relative=rms(diff)/rms(total),
                                        along=along,perp=rms(orthogonal),nearer="total" if along<.5 else "Q"))
assert len(summary)==324 and len(out)==324
write("scores",summary)
print(host,"min effective count",min(t["neff"] for t in out))
print("FIRE_CORE_BALANCE_VERIFIED")
