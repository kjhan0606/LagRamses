"""Separate the limiter from the Riemann solver on identical gas states."""
from pathlib import Path
import json, subprocess, sys
import numpy as np
from peak_sonic_exposure import extract

mode=sys.argv[1]
fields,offset,units,a,level,radius=extract(mode)
n=radius
mid=fields.shape[1]//2
start=mid-n//2
sl=slice(start-2,start+n+2)
data=fields[:5,sl,sl,sl].copy()
assert np.isfinite(data).all()
def primitive(u):
    rho=u[0]
    assert rho.min()>0
    v=u[1:4]/rho
    e=u[4]/rho-.5*(v*v).sum(0)
    return v,e
v,e=primitive(data)
assert e.min()>0
dx=2.**(-level)
cfl_dt=.2*dx/np.max(abs(v).sum(0)+3*np.sqrt(10/9*e))
dt=min(.0425,cfl_dt)
def solve(u):
    with open("patch.bin","wb") as f:
        np.array([n],dtype=np.int32).tofile(f)
        np.array([dx,dt]).tofile(f)
        u.transpose(0,3,2,1).tofile(f)
    subprocess.run(["./probe"],check=True)
    du=np.fromfile("flux.bin").reshape(2,4,5,n,n,n).transpose(0,1,2,5,4,3)
    assert np.isfinite(du).all()
    Path("flux.bin").unlink()
    return du
# Check memory order, constant-state conservation and a resolved contact.
uniform=np.zeros_like(data)
uniform[0]=1
uniform[4]=e.mean()
assert not np.any(solve(uniform))
uniform[0,n//2+2:]=1.1
contact=solve(uniform)
assert np.max(abs(contact[:,2,0]))<1e-12 and contact[0,0,0,n//2-1,0,0]>0
assert np.all(contact[0,0,0,n//2-1,:,:]==contact[0,0,0,n//2-1,0,0])
du=solve(data)
u=data[:,2:-2,2:-2,2:-2]
vel,thermal=primitive(u)
assert np.finfo(np.longdouble).eps < np.finfo(float).eps
_,initial=primitive(u.astype(np.longdouble))
assert initial.min()>0 and np.min(u[0])>1e-10 and np.min(initial)>1e-20
assert np.all(np.isfinite(initial))
# Recompute the final conserved-state sum and kinetic subtraction in extended precision.
# Fluxes themselves are still evaluated by the original double precision Fortran routine.

def rms(t):
    return float(np.sqrt(np.mean(t*t)))
def ratio(t,ref):
    return rms(t)/rms(ref)
report=dict(initial_min=float(initial.min()),mode=mode,cfl_dt=float(cfl_dt),aexp=a,side=n,dx_kpc=units.box_kpc*dx)
for index,step in enumerate(du):
    out=dict(dt_code=dt/2**index)
    delta=[]
    failures=[]
    for name,d in zip(("llf1","llf9","hllc1","llf0"),step):
        v1,e1=primitive(u+d)
        delta.append(v1-vel)
        _,precise=primitive(u.astype(np.longdouble)+d.astype(np.longdouble))
        bad=e1<=0
        np.testing.assert_array_equal(bad,precise<=0)
        failures.append(bad)
        if bad.any():
            v2=(vel[:,bad]**2).sum(0)
            assert np.all(abs(precise[bad])>100*np.finfo(float).eps*v2)

        out[name]=dict(nonpositive=int((e1<=0).sum()),min_thermal=float(e1.min()),precise_min=float(precise.min()),
                       initial_bad_median=float(np.median(thermal[bad])) if bad.any() else None,
                       density_rms=rms(d[0]/u[0]),velocity_rms=rms(v1-vel))
    out["both_bad"]=int(np.sum(failures[0]&failures[2]))
    for name,i,j in (("limiter",1,0),("solver",0,2),("first_order",3,0)):
        out[name]=dict(relative_density_change=ratio((step[i,0]-step[j,0])/u[0],step[j,0]/u[0]),
                       relative_velocity_change=ratio(delta[i]-delta[j],delta[j]))
    report[str(index)]=out
print(json.dumps(report,indent=2,allow_nan=False))
