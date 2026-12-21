"""Separate sensitivity to the transferred pattern from host-dependent amplitude."""
import csv
import sys
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, ".")
import response as op
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def values(sign, scale):
    cells = gas.copy()
    cells[:,3] *= 1 + sign*scale*opt[groups]
    np.testing.assert_allclose(cells[:,3].sum(),mass.sum(),rtol=1.e-10)
    p = poisson(assign([cells,stars],n,dx),dx,.25)
    bar = op.inward(p)
    np.testing.assert_allclose(bar,b0,rtol=1.e-10,atol=0.)
    return op.ratio(bar+op.inward(poisson(phantom(p,dx),dx)))


check()
host = sys.argv[1]
directions = read("direction")
ref = [t for t in read("profiles") if t["n"]=="512" and t["sign"]=="0" and float(t["r"]) in (8.25,10.25)]
assert len(ref)==2 and len(directions)==10 and all(t["host"]==host for t in directions+ref)
with np.load("particles.npz", allow_pickle=False) as src:
    normal = frame(src["gas"],10.)
    gas, stars = [src[k][:,:4].astype(float) for k in ("gas","star")]
R = np.linalg.norm(gas[:,:3]-(gas[:,:3]@normal)[:,None]*normal,axis=1)
groups = np.searchsorted([float(t["end"]) for t in directions[:-1]],R,side="right")
mass = np.bincount(groups, weights=gas[:,3])
np.testing.assert_allclose(mass,[float(t["gas"]) for t in directions],rtol=1.e-11)
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal,e1)
theta = np.arange(256)*2*np.pi/256
op.rays = np.cos(theta[:,None])*e1 + np.sin(theta[:,None])*e2
op.points = (np.array([8.25,10.25])[:,None,None]*op.rays).reshape(-1,3)
n,dx = 512,.125
op.n,op.dx,op.group,op.gas = n,dx,groups,gas
p = poisson(assign([gas,stars],n,dx),dx,.25)
b0 = op.inward(p)
q = b0 + op.inward(poisson(phantom(p,dx),dx))
for k,g in (("bar",b0),("Q",q)):
    np.testing.assert_allclose(g*SI,[float(t[k]) for t in ref],atol=0,rtol=1.e-10)
h = op.transpose_ring(10.25)/q[1]-op.transpose_ring(8.25)/q[0]
grad = op.annuli(op.pullback(p,h))/np.log(10.)
del h,p
mat = np.array([[float(t[k]) for t in directions] for k in ("gas","db1","db2")])
mat /= np.linalg.norm(mat,axis=1)[:,None]
_,sv,vh = np.linalg.svd(mat, full_matrices=False)
assert sv.min()>1.e-9
nullgrad = grad - vh.T@(vh@grad)
trial = np.array([float(t["change"]) for t in directions])
fit = linprog(-grad/np.linalg.norm(grad),A_eq=mat,b_eq=np.zeros(3),
              bounds=(-.2,.2),method="highs")
assert fit.success
opt = fit.x
for d in (trial,opt):
    assert np.max(abs(d))<=.2000001 and np.max(abs(mat@d))<1.e-11
    np.testing.assert_allclose(nullgrad@d,grad@d,rtol=1.e-8,atol=1.e-12)
assert abs(grad@trial)<=grad@opt+1.e-11
print(host, "direction ready",flush=True)
step = 1.e-4
finite = (values(1,step)-values(-1,step))/(2*step)
np.testing.assert_allclose(finite,grad@opt,rtol=2.e-6,atol=2.e-8)
minus,plus = values(-1,1.),values(1,1.)
old = {int(t["sign"]):float(t["Q"]) for t in read("contrast") if t["n"]=="512"}
np.testing.assert_allclose(old[0],op.ratio(q),atol=1.e-12,rtol=0)
write("sensitivity",[dict(host=host,initial=old[0],transfer=old[1]-old[-1],linear_transfer=2*(trial@grad),
    optimal_linear=2*(opt@grad),linear_fraction=(trial@grad)/(opt@grad),
    finite_error=finite-opt@grad,minus=minus,plus=plus,span=plus-minus,
    rms=.2*np.linalg.norm(nullgrad)/np.sqrt(7.),mass_fraction=.5*(mass@abs(opt))/mass.sum())])
write("annuli",[dict(host=host,start=t["start"],end=t["end"],transferred=trial[j],optimized=opt[j],
                      derivative=grad[j],projected=nullgrad[j]) for j,t in enumerate(directions)])
print("HOST_GRADIENT_VERIFIED")
