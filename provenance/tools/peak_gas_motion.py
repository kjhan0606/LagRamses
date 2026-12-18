"""Project peculiar motions onto rigid rotation and isotropic contraction."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

def norm2(x):
    return (x*x).sum(-1)

def project(x, v, mass):
    w = mass/mass.sum(1,keepdims=True)
    def avg(a):
        return np.einsum('ij,ijk->ik',w,a)
    def mean(a):
        return np.einsum('ij,ij->i',w,a)
    r = x-avg(x)[:,None,:]
    bulk = avg(v)
    dv = v-bulk[:,None,:]
    j = avg(np.cross(r,dv))
    rr = mean(norm2(r))
    inertia = rr[:,None,None]*np.eye(3)-np.einsum('ij,ijk,ijl->ikl',w,r,r)
    omega = np.linalg.solve(inertia,j[...,None])[...,0]
    rot = np.cross(omega[:,None,:],r)
    inward = -mean((r*dv).sum(-1))/rr
    contraction = -inward[:,None,None]*r
    residual = dv-rot-contraction
    total, spin, radial, rest = [mean(norm2(a)) for a in (dv,rot,contraction,residual)]
    np.testing.assert_allclose(total,spin+radial+rest,rtol=1e-10,atol=1e-25)
    np.testing.assert_allclose(mean(norm2(v)),norm2(bulk)+total,rtol=1e-10)
    return np.column_stack([np.sqrt(total),np.sqrt(norm2(j)),spin/total,inward*np.sqrt(rr),radial/total,rest/total])

def read(root):
    report = json.loads((root/'summary.json').read_text())
    meta = report['saved']
    path = root/'output_00001/data_00001.h5'
    np.testing.assert_allclose(meta['aexp'],.020007157295234,rtol=1e-10,atol=0)
    u = physical_units(path,meta['aexp'],meta['boxlen_ini'],meta['h0'],meta['omega_m'])
    gas = np.full((256,256,256,4),np.nan)
    with h5py.File(path) as f:
        amr = f['amr/level_8']
        hydro = f['hydro/level_8']
        assert report['leaves']==256**3==amr['son_flag'].size and not amr['son_flag'][:].any()
        for i in range(0,128**3,65536):
            sl = slice(i,i+65536)
            grid = grid_parent_coordinates(np.column_stack([amr[f'xg_{k}'][sl] for k in (1,2,3)]),8)
            xyz = (2*grid[:,None,:]+CHILD_BITS).reshape(-1,3)
            gas[tuple(xyz.T)] = np.column_stack([hydro[f'uold_{k}'][8*i:8*sl.stop] for k in (1,2,3,4)])
    assert np.isfinite(gas).all() and gas[...,0].min()>0
    np.testing.assert_allclose(gas[...,0].mean(),meta['gas_mass_code'],rtol=1e-10)
    gas[...,1:] *= (u.box_kpc*M_PER_KPC/u.time_seconds/1000)/gas[...,0,None]
    return gas,u.box_kpc/256,report['sites_xyz']

if __name__ == "__main__":
    sites = dict(np.load('sites.npz',allow_pickle=False))
    with open('pilot.tsv') as f:
        pilots = list(csv.DictReader(f,delimiter='\t'))
    sites['pilot'] = np.array([[int(row['i'+k]) for k in 'xyz'] for row in pilots])
    names = ['internal_rms_kms','specific_j_kpc_kms','rotation_fraction','inward_kms','homologous_fraction','remaining_fraction']
    summary = {}
    for label in sys.argv[1:]:
        gas,dx,known = read(Path(label))
        np.testing.assert_array_equal(known,sites['q'])
        summary[label] = dict(dx_kpc=dx)
        for radius in (2,4):
            off = np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
            off = off[norm2(off)<=radius**2]
            x = off[None,:,:]*dx
            test = project(x, np.cross([0.,0.,2.],x)-x+[10.,2.,1.],np.ones(x.shape[:2]))
            np.testing.assert_allclose(test[0,[2,4,5]],[8/11,3/11,0],atol=1e-13)
            for key, xyz in sites.items():
                rows = []
                for i in range(0,len(xyz),256):
                    idx = (xyz[i:i+256,None,:]+off)%256
                    a = gas[tuple(np.moveaxis(idx,-1,0))]
                    rows.append(project(np.broadcast_to(x,a[...,1:].shape),a[...,1:],a[...,0]))
                table = np.vstack(rows)
                assert np.isfinite(table).all()
                name = f'{key}_{radius}'
                np.save(f'{label}_{name}.npy',table,allow_pickle=False)
                item = dict(zip(names,np.median(table,axis=0)))
                item['inward_count'] = int((table[:,3]>0).sum())
                item['count'] = len(table)
                if key=='pilot':
                    item['by_site'] = {p['sample_signs']:dict(zip(names,row)) for p,row in zip(pilots,table)}
                summary[label][name] = item
        del gas
    print(json.dumps(summary,indent=2,allow_nan=False))
