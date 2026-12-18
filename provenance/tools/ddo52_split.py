"""Attribute DDO 52 boundary shifts using identical density and matched force averages."""
import csv
import subprocess
import numpy as np
from ddo52_edge import (n, d, wide, maps, rho, xy, angle, cut, sample, PRIMARY,
                         contrast, halo_predictions, r, mass)

edge = 3.5
vol = wide[:,5]**3
ids = d.owner(wide,n)
original = np.array([np.bincount(ids.ravel(),weights=a.ravel())/(n**3*vol) for a in rho])
np.testing.assert_allclose(original@vol,[a.mean() for a in rho],rtol=1e-12,atol=0)
del ids


def solve(rows,values):
    assert values.shape==(2,len(rows)) and np.isfinite(values).all()
    np.testing.assert_allclose(values@rows[:,5]**3,original@vol,rtol=1e-12,atol=0)
    with open('leaves.bin','wb') as stream:
        np.array([len(rows),d.LEVEL],dtype=np.int32).tofile(stream)
        np.array([d.A0,d.COEFF]).tofile(stream)
        rows[:,1].astype(np.int32).tofile(stream)
        rows[:,2:5].tofile(stream)
        values.tofile(stream)
    subprocess.run(['srun','--mpi=pmi2','-n1','./native'],check=True)
    forces = np.fromfile('forces.bin').reshape(2,2,len(rows),3)
    assert np.isfinite(forces).all()
    return forces


def project(rows,forces,axis,limit):
    return np.array([[sample(rows,f,axis,limit) for f in pair] for pair in forces])


def parts(values):
    changes = np.diff(values)
    np.testing.assert_allclose(changes.sum(),values[-1]-values[0],atol=1e-13)
    return [values[-1]-values[0], *changes]


def previous(name):
    with open(f'{name}{n}.csv') as f:
        return [a for a in csv.DictReader(f) if a['sampler']=='centres' and float(a['edge_kpc'])==edge]


prev = {(a['map'],a['axis'],a['field'],int(a['arcsec'])):a for a in previous('profiles')}
gaps = {(a['map'],a['axis'],a['family'],float(a['stellar']),float(a['concentration'])):a
        for a in previous('gaps')}
assert len(prev)==24 and len(gaps)==72
base = project(wide,solve(wide,original),0,6)
profiles,model = [],[]
for axis in (0,1):
    narrow = cut(axis,edge)
    lookup = d.owner(narrow,n)
    parent = lookup[tuple((wide[:,2:5]*n).astype(int).T)]
    del lookup
    assert np.all(abs(wide[:,2:5]-narrow[parent,2:5])+wide[:,5,None]/2<=narrow[parent,5,None]/2)
    np.testing.assert_array_equal(np.bincount(parent,weights=vol),narrow[:,5]**3)
    def restrict(a):
        return np.bincount(parent,weights=a*vol)/narrow[:,5]**3
    coarse = np.array([restrict(a) for a in original])
    frozen = solve(wide,coarse[:,parent])
    same_density = project(wide,frozen,axis,6)
    averaged = np.stack([restrict(a) for a in frozen.transpose(0,1,3,2).reshape(-1,len(wide))])
    averaged = averaged.reshape(2,2,3,-1).transpose(0,1,3,2)
    control = project(narrow,averaged,axis,edge)
    actual = project(narrow,solve(narrow,coarse),axis,edge)
    stages = np.stack([base,same_density,control,actual])
    med = np.median(stages,axis=-1)
    assert med.min()>0 and np.isfinite(stages).all()
    for i,key in enumerate(maps):
        for j,field in enumerate(('Newton','QUMOND')):
            for k,R in enumerate(PRIMARY):
                a = stages[:,i,j,k]/med[0,i,j,k]
                total = a[-1]-a[0]
                idx = np.argmax(abs(total))
                old = prev[key,'xy'[axis],field,R]
                np.testing.assert_allclose(abs(total[idx]),float(old['max_ray_delta_over_median']),atol=1e-8)
                v = np.sqrt(med[:,i,j,k]/med[0,i,j,k])
                np.testing.assert_allclose(v[-1]-1,float(old['speed_shift']),atol=1e-8)
                profiles.append([n,key,'xy'[axis],field,R,np.degrees(angle[idx]),abs(xy[axis,k,idx])-edge,
                                 *parts(a[:,idx]),*parts(v)])
        values = {}
        for b,q in med[:,i]*1.2e-10:
            Q = contrast(r,q)
            _,halos,_ = halo_predictions(r,np.arange(3),mass,b,key)
            for a in halos:
                for family,col in [('nfw','primary_contrast_dex'),('dc14','dc14_primary_contrast_dex')]:
                    ident = (key,'xy'[axis],family,a['stellar_offset_dex'],a['concentration_offset_dex'])
                    values.setdefault(ident,[]).append(Q-a[col])
        for ident,v in values.items():
            np.testing.assert_allclose([v[-1],v[-1]-v[0]],[float(gaps[ident][c]) for c in ('gap','shift')],atol=1e-8)
            model.append([n,*ident,*parts(v)])
    print('CHECKED',n,axis,flush=True)

cols = ['total','density','sampling','operator']
for name,table,labels in [
    ('rays',profiles,'mesh map axis field arcsec angle_deg distance_kpc'.split()+cols+['speed_'+k for k in cols]),
    ('models',model,'mesh map axis family stellar concentration'.split()+cols)]:
    with open(f'{name}{n}.csv','x') as f:
        writer = csv.writer(f)
        writer.writerow(labels)
        writer.writerows(table)
        for field in (('QUMOND','Newton') if name=='rays' else ('nfw','dc14')):
            a = np.array([row[6:] if name=='models' else row[7:] for row in table if row[3]==field])
            print(n,field,'absolute maxima',np.max(abs(a),axis=0),flush=True)
