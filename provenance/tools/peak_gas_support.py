"""Instantaneous gas moments in compact spheres on a uniform patch of leaf cells."""
from pathlib import Path
import json
import sys
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS,grid_parent_coordinates
from ramses_snapshot_units import physical_units,M_PER_KPC

def grad(a,k):
    return .5*(np.roll(a,-1,k)-np.roll(a,1,k))

def measure(x,rho,v,g,pressure,R):
    # x in cell units, g in squared velocity per cell, pressure in rho*v^2.
    # W and the support of its centred difference lie inside the patch.
    w=np.maximum(0,1-(x*x).sum(0)/R**2)**3
    assert all(not np.take(w,[0,-1],axis=k).any() for k in range(3))
    mw=w*rho
    mass=mw.sum()
    use=w>0
    m=mw[use]/mass
    def centre(a):
        z=a[:,use]
        return z-(z@m)[:,None]
    y,u=map(centre,(x,v))
    cov=(y*m)@y.T
    inertia=np.trace(cov)*np.eye(3)-cov
    j=np.cross(y.T,u.T).T@m
    vv=np.sum(u**2*m)
    collapse=-np.sum(y*u*m)/np.sqrt(np.trace(cov))
    rotation=j@np.linalg.solve(inertia,j)
    assert 0<=rotation+collapse**2<=vv*(1+1e-10)
    gravity=None if g is None else -np.sum(y*centre(g)*m)
    # Sum -W (x-x_cm).grad P and check via discrete summation by parts.
    p=pressure-pressure[use].mean()
    press=0.
    check=0.
    for k in range(3):
        wx=w*(x[k]-np.sum(x[k][use]*m))
        press-=np.sum(wx*grad(p,k))/mass
        check+=np.sum(p*grad(wx,k))/mass
    np.testing.assert_allclose(press,check,atol=1e-15,rtol=1e-10)
    return dict(rms_radius_cells=np.sqrt(np.trace(cov)),cells=int(use.sum()),weighted_mass=mass,gravity=gravity,
                pressure=press,peculiar_v2=vv,rotation_v2=rotation,
                inward_speed=collapse,rotation_fraction=rotation/vv if vv else None,
                contraction_fraction=collapse**2/vv if vv else None)

# Homologous contraction plus rigid rotation. Pressure and gravity cancel.
x=np.indices((17,)*3,dtype=float)-8
v=-.3*x+np.stack([-x[1],x[0],x[2]*0])+4
test=measure(x,np.ones_like(x[0]),v,-x+7,200-(x*x).sum(0)/2,6)
np.testing.assert_allclose([test['pressure'],test['rotation_v2']+test['inward_speed']**2],
                           [test['gravity'],test['peculiar_v2']],rtol=1e-12)
assert test['inward_speed']>0
mode=sys.argv[1]
assert mode in ('parent','zoom','lcdm')
meta=json.loads(Path('target.json').read_text())
assert meta['site']=='l_PP'
lcdm=mode=='lcdm'
zoom=mode=='zoom'
level=14 if zoom else 8
n=2**level
pos=np.array(meta['shifted_box']) if zoom else (np.array(meta['original_xyz'])+.5)/256
radii=[8,16,32,64] if zoom else [4,8,16]
guard=max(radii)+2
shape=(2*guard+1,)*3
data=np.full((5 if lcdm else 8,)+shape,np.nan)
path=Path('run/output_00001/data_00001.h5')
with h5py.File(path) as h:
    def attr(k):
        return np.asarray(h['header'].attrs[k]).item()
    a,box,h0,om=map(attr,('aexp','boxlen_ini','h0','omega_m'))
    assert attr('nstep_coarse')==(8 if zoom else (28 if lcdm else 621))
    if not zoom:
        np.testing.assert_allclose(a,.020007157295234,rtol=1e-10,atol=0)
    np.testing.assert_allclose(1-om,attr('omega_l'),atol=1.e-6)
    H=h0*np.sqrt(om/a**3+(1-om))/1000
    np.testing.assert_allclose([box,h0,om],[100,67.36,.315 if lcdm else .0493017],rtol=1e-6)
    units=physical_units(path,a,box,h0,om)
    key=f'level_{level}'
    amr=h['amr'][key]
    fields=[h['hydro'][key][f'uold_{i}'] for i in range(1,6)]
    if not lcdm:
        fields.extend(h['gravity'][key][f'f_{i}'] for i in range(1,4))
    counts=np.zeros(shape,dtype=np.int32)
    for first in range(0,len(amr['xg_1']),32768):
        sl=slice(first,first+32768)
        block=slice(first*8,sl.stop*8)
        grid=grid_parent_coordinates(np.column_stack([amr[f'xg_{i}'][sl] for i in (1,2,3)]),level)
        cells=(grid[:,None,:]*2+CHILD_BITS).reshape(-1,3)
        offset=(cells-np.floor(n*pos).astype(int)+n//2)%n-n//2
        keep=(np.abs(offset)<=guard).all(1)&(amr['son_flag'][block]==0)
        if not keep.any():continue
        idx=tuple((offset[keep]+guard).T)
        np.add.at(counts,idx,1)
        for dest,source in zip(data,fields):
            dest[idx]=source[block][keep]
x=np.indices(shape,dtype=float)-guard+(.5-n*pos%1)[:,None,None,None]
assert np.all(counts==1) and np.isfinite(data).all()
rho=data[0]
assert rho.min()>0
velocity=units.box_kpc*M_PER_KPC/units.time_seconds/1000
v=data[1:4]/rho*velocity
g=None if lcdm else data[5:]*velocity**2/n
pressure=(data[4]*velocity**2-.5*rho*(v*v).sum(0))*(2/3)
assert pressure.min()>0
report=dict(mode=mode,aexp=a,level=level,H_kms_kpc=H,cell_kpc=units.box_kpc/n)
for R in radii:
    row=measure(x,rho,v,g,pressure,R)
    row['weighted_mass_msun']=row.pop('weighted_mass')*units.mass_msun/n**3
    expansion=H*units.box_kpc/n
    row['hubble_speed']=expansion*row['rms_radius_cells']
    row['net_inward_speed']=row['inward_speed']-row['hubble_speed']
    physical=measure(x,rho,v+expansion*x,g,pressure,R)
    np.testing.assert_allclose(physical['inward_speed'],row['net_inward_speed'],rtol=1e-11,atol=1e-11)
    np.testing.assert_allclose(physical['rotation_v2'],row['rotation_v2'],rtol=1e-7,atol=1e-15)
    report[str(R)]=row
print(json.dumps(report,indent=2,allow_nan=False))
