"""One-step finite-volume control for adiabatic diagonal expansion without body forces."""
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
coords=np.moveaxis(np.indices((6,6,6)),0,-1)-2
cases=[]
# The driver has fixed dx and dt. Euler transport depends on dt/dx.
# Scaling both by the same factor therefore only changes the input slopes.
with open('stencils.bin','xb') as out:
    for label,v in [('static',np.zeros(3)),('bulk',bulk)]:
        for factor in [0,1,2,4,8,16,32,64,128]:
            grad=dv/factor if factor else np.zeros(3)
            d=np.zeros((6,6,6,21))
            d[...,0]=den
            vel=v+coords*grad
            d[...,1:4]=vel*den
            d[...,4]=e0+den*(.5*np.sum(vel**2,axis=-1)+(grad@grad)/24)
            d[...,6:8]=den*np.array([.76,.24])
            cases.append((label,v,factor,grad,d))
    np.array([len(cases)],dtype=np.int32).tofile(out)
    for *_,d in cases:
        d.ravel(order='F').tofile(out)
subprocess.run(['./driver'],check=True)
raw=np.fromfile('increments.bin').reshape(len(cases),2,4,160)
assert np.isfinite(raw).all()
rows=[]
for i,(label,v,factor,grad,d) in enumerate(cases):
    for it,dt in enumerate((.085,.0425)):
        stretch=1.+dt/dx*grad
        rho=den/stretch.prod()
        center=v/stretch
        heat=e0/stretch.prod()**gamma
        subgrid=rho*np.sum((grad/stretch)**2)/24
        # Independently integrate the exact total energy by two Gauss nodes per axis.
        pts=(np.indices((2,2,2)).reshape(3,-1).T-.5)/np.sqrt(3.)
        velocity=center+pts*(grad/stretch)
        E=heat+.5*rho*np.sum(velocity**2,axis=1).mean()
        np.testing.assert_allclose(E,heat+subgrid+.5*rho*(center@center),rtol=1e-14,atol=0)
        for m,method in enumerate(('HLLC2','HLLC1','LLF1','LLF9')):
            state=d[2,2,2,:5]+raw[i,it,m,:5]
            if not factor:
                np.testing.assert_allclose(state,d[2,2,2,:5],rtol=1.e-14,atol=0)
            assert state[0]>0 and thermal(state)>0
            rows.append(dict(frame=label,refinement=factor,dt_over_dx=dt/dx,method=method,
                subcell_over_heat=subgrid/heat,density_error=state[0]/rho-1,
                thermal_error=(thermal(state)-subgrid-heat)/heat,
                energy_error=(state[4]-E)/heat,
                velocity_error_over_sound=np.linalg.norm(state[1:4]/state[0]-center)/np.sqrt(gamma*(gamma-1)*heat/rho)))
write('expansion',rows)
