"""Move a final x or y refinement interface through the DDO 52 H I rings."""
import csv
import json
from pathlib import Path
import subprocess
import numpy as np
from scipy.ndimage import map_coordinates
import ddo52_amr_extent as d
from ddo52_fixed_field import LIGHT, PRIMARY, contrast, halo_predictions

n = d.N
dx = 64/n
maps = ['natural','robust']
rho = [d.density(key) for key in maps]
wide = d.mesh(6,1)
mass = json.loads(LIGHT.read_text())['mass_Msun_ML05']['measured_inner_plus_outer_exponential']
r = np.array(PRIMARY)*10300*np.pi/648000
angle = np.arange(4096)*2*np.pi/4096
unit = np.array([np.cos(angle),np.sin(angle)])
xy = r[:,None]*unit[:,None,:]
old = json.loads(Path(f'native{n}.json').read_text())
with open('native_pairs.csv') as stream:
    prior = {(a['map'],a['control'],float(a['stellar']),float(a['concentration'])):float(a['native'])
             for a in csv.DictReader(stream) if int(a['mesh'])==n and a['R']=='6' and a['Z']=='1'}
assert len(prior)==38


def cut(axis,edge):
    assert edge%(2*dx)==0
    flag = (wide[:,1]==d.LEVEL)&(abs(wide[:,2+axis]-.5)*64>edge)
    if not flag.any():
        assert edge==6
        return wide
    parents,counts = np.unique(np.floor(wide[flag,2:5]*n/2),axis=0,return_counts=True)
    assert np.all(counts==8)
    rows = np.zeros((len(parents),7))
    rows[:,1] = d.LEVEL-1
    rows[:,2:5] = (parents+.5)*2/n
    rows[:,5] = 2/n
    return np.vstack((wide[~flag],rows))


def sample(rows,field,axis,edge):
    # Interpolate the two midplane neighbours at their true cell centres.
    x,y,z = ((rows[:,2:5]-.5)*64).T[[axis,1-axis,2]]
    h = rows[:,5]*64
    sel = (abs(z)==h/2)&(abs(x)<6)&(abs(y)<6)
    assert np.all(h[sel]==np.where(abs(x[sel])<edge,dx,2*dx))
    grid = np.unique(x[sel])
    width = np.where(abs(grid)<edge,dx,2*dx)
    np.testing.assert_allclose(np.diff(grid),(width[:-1]+width[1:])/2)
    ix = np.searchsorted(grid,xy[axis])
    assert ix.min()>0 and ix.max()<len(grid)
    t = (xy[axis]-grid[ix-1])/(grid[ix]-grid[ix-1])
    force = np.zeros_like(xy)
    for j,X in enumerate(grid):
        k = np.flatnonzero(sel&(x==X))
        k = k[np.lexsort((z[k],y[k]))].reshape(-1,2)
        Y = y[k[:,0]]
        np.testing.assert_array_equal(Y,y[k[:,1]])
        np.testing.assert_allclose(np.diff(Y),width[j])
        assert Y.min() < -r[-1] and Y.max() > r[-1]
        F = field[k,:2].mean(axis=1)
        for index,weight in [(ix-1,1-t),(ix,t)]:
            take = index==j
            for a in range(2):
                force[a,take] += weight[take]*np.interp(xy[1-axis,take],Y,F[:,a])
    return -(force*unit[:,None,:]).sum(axis=0)/d.A0


def replicated(ids,field):
    # Replicate leaf values on a virtual fine lattice as in the original analysis.
    # Only the two central planes contribute at z=0.
    coords = xy/dx+(n-1)/2
    planes = ids[:,:,n//2-1:n//2+1]
    return -sum(unit[j]*map_coordinates(field[planes,j].mean(axis=2),coords,order=1)
                for j in range(2))/d.A0


if __name__ == "__main__":
    shifts,profiles = [],[]
    baseline = {}
    for axis,edge in [(0,6),(0,5),(1,5),(0,3.5),(1,3.5)]:
        rows = cut(axis,edge)
        ids = d.owner(rows,n)
        print('MESH',n,axis,edge,len(rows),flush=True)
        with open('leaves.bin','wb') as stream:
            np.array([len(rows),d.LEVEL],dtype=np.int32).tofile(stream)
            np.array([d.A0,d.COEFF]).tofile(stream)
            rows[:,1].astype(np.int32).tofile(stream)
            rows[:,2:5].tofile(stream)
            for source in rho:
                avg = np.bincount(ids.ravel(),weights=source.ravel())/(n*rows[:,5])**3
                np.testing.assert_allclose(avg@rows[:,5]**3,source.mean(),rtol=1e-12,atol=0)
                avg.tofile(stream)
        subprocess.run(['srun','--mpi=pmi2','-n1','./native'],check=True)
        fields = np.fromfile('forces.bin').reshape(2,2,len(rows),3)
        for key,pair in zip(maps,fields,strict=True):
            for mode in ('centres','replicated'):
                rays = np.array([sample(rows,a,axis,edge) if mode=='centres' else replicated(ids,a) for a in pair])
                assert np.isfinite(rays).all()
                if edge==6:
                    if mode=='centres':
                        baseline[key]=rays
                    np.testing.assert_allclose(rays,baseline[key],atol=1e-12)
                med = np.median(rays,axis=2)
                assert med.min()>0
                speed = np.sqrt(med*1.2e-8*r*3.0856775814913673e21)/1e5
                config = [n,key,'xy'[axis],edge,mode]
                for k,field in enumerate(('Newton','QUMOND')):
                    ref, = (a for a in old if a['map']==key and a['radius']==6 and a['height']==1 and a['field']==field)
                    if edge==6:
                        np.testing.assert_allclose(speed[k],ref['speed_kms'],rtol=1e-8)
                    for j,R in enumerate(PRIMARY):
                        change = abs(rays[k,j]-baseline[key][k,j])/np.median(baseline[key][k,j])
                        profiles.append(config+[field,R,speed[k,j],speed[k,j]/ref['speed_kms'][j]-1,
                            np.max(change),np.count_nonzero(rays[k,j]<=0)])
                b,q = med*1.2e-10
                Q = contrast(r,q)
                _,halos,_ = halo_predictions(r,np.arange(3),mass,b,key)
                for a in halos:
                    ds,dc = a['stellar_offset_dex'],a['concentration_offset_dex']
                    for family,col in [('nfw','primary_contrast_dex'),('dc14','dc14_primary_contrast_dex')]:
                        gap = Q-a[col]
                        shift = gap-prior[key,family,ds,dc]
                        if edge==6:
                            assert abs(shift)<1e-8
                        shifts.append(config+[family,ds,dc,Q,a[col],gap,shift])
        del ids

    for name,data,labels in [('profiles',profiles,'field arcsec speed_kms speed_shift max_ray_delta_over_median outward'),
                             ('gaps',shifts,'family stellar concentration qumond halo gap shift')]:
        with open(f'{name}{n}.csv','x') as f:
            writer = csv.writer(f)
            writer.writerow(('mesh map axis edge_kpc sampler '+labels).split())
            writer.writerows(data)
