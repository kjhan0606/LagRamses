"""Fixed-time finite-volume control for adiabatic diagonal expansion without body forces."""
import csv
from pathlib import Path
import subprocess
import sys

import numpy as np
sys.path.insert(0,'.')
from g434_qwork import parse


def write(name,rows):
    with open(name+'.csv','x') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def thermal(u):
    return u[4]-.5*(u[1:4]@u[1:4])/u[0]


site=parse(Path('site.txt').read_text())
u=np.asarray(site['old'])
den=u[0]
bulk=u[1:4]/den
e0=thermal(u)
with open('cell.csv') as f:
    ref=next(csv.DictReader(f))
assert int(ref['step'])==276 and site['step']==276
np.testing.assert_allclose([e0,den],[float(ref['transport_energy_before']),float(ref['density'])],rtol=1e-12,atol=0)
with open('faces.csv') as f:
    faces=list(csv.DictReader(f))
assert len(faces)==6 and all(t['level']=='12' and float(t['area_fraction'])==1. for t in faces)
g=np.array([[float(t['velocity_jump']) for t in faces if t['axis']==axis] for axis in 'xyz'])
assert g.shape==(3,2) and np.all(g>0)
dv=g.mean(axis=1)
# For linearly varying velocity in a uniform-density cubic cell, the unresolved
# kinetic energy per volume is rho * sum(dv_i^2)/24 for the diagonal gradient.
write('gradients',[dict(gradient=label,**dict(zip('xyz',v)),subcell_over_thermal=den*(v@v)/(24*e0))
                   for label,v in [('centred',dv),('minmod',g.min(axis=1))]])
dx=1./4096
gamma=5/3
cases=[]
methods=['HLLC2','HLLC1','LLF1','LLF9']
with open('cases.txt','x') as out:
    for frame,v in [('static',np.zeros(3)),('bulk',bulk)]:
        for f in [1,2,4,8]:
            for steps in ([1,2,4,8] if f==1 else [f]):
                for m,name in enumerate(methods,1):
                    print(len(cases),f,steps,m,den,e0,*v,*(dv/f),file=out)
                    cases.append((frame,v,f,steps,name))
subprocess.run(['./driver'],check=True)
states=np.loadtxt('states.txt')
assert states.shape==(len(cases),7) and np.isfinite(states).all() and states[:,-1].min()>0
with open('first.csv') as stream:
    previous=list(csv.DictReader(stream))
s=1.+.085/dx*dv
rho=den/s.prod()
heat=e0/s.prod()**gamma
rows=[]
for i,(frame,v,f,steps,name) in enumerate(cases):
    assert i==states[i,0]
    state=states[i,1:6]
    center=v/s
    sub=rho*np.sum((dv/s/f)**2)/24
    err=(thermal(state)-sub-heat)/heat
    if steps==1:
        old,=[r for r in previous if r['method']==name and r['frame']==frame
              and int(r['refinement'])==1 and float(r['dt_over_dx'])>340]
        np.testing.assert_allclose(err,float(old['thermal_error']),atol=2.e-12,rtol=0)
    rows.append(dict(frame=frame,method=name,factor=f,steps=steps,elapsed=.085,
                     thermal_error=err,subcell_over_heat=sub/heat,density_error=state[0]/rho-1,
                     velocity_error_over_sound=np.linalg.norm(state[1:4]/state[0]-center)/np.sqrt(gamma*(gamma-1)*heat/rho),
                     min_internal=states[i,-1]))
write('fixed',rows)
