"""Geometric clearance around a fixed initial target in an evolved LCDM zoom."""
from pathlib import Path
import sys
import json
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates, CHILD_BITS
from ramses_snapshot_units import physical_units


def distance2(x, centre, half=0.):
    d = np.abs((x-centre+.5)%1.-.5)
    if half:
        d = np.maximum(d-half,0.)
    return np.sum(d*d,axis=1)


def radii(fine2,coarse2,mesh2,number):
    r2 = np.partition(fine2,number-1)[number-1]
    lim2 = min(coarse2,mesh2)
    return dict(r_count=float(np.sqrt(r2)),r_coarse_particle=float(np.sqrt(coarse2)),
                r_coarse_leaf=float(np.sqrt(mesh2)),r_clear=float(np.sqrt(lim2)),
                fine_strictly_inside=int(np.count_nonzero(fine2<lim2)),
                fits=bool(r2<lim2))


def test():
    centre=np.array([.9375,0.,.5])
    x=np.array([[.0625,0.,.5],[.9375,.875,.625],[.9375,0.,.5]])
    np.testing.assert_array_equal(distance2(x,centre),np.array([1,2,0])/64)
    np.testing.assert_array_equal(distance2(x,centre,.0625),np.array([1,2,0])/256)
    r=radii(np.array([4,1,9,4]),9,4,2)
    assert not r['fits'] and r['fine_strictly_inside']==1 and r['r_count']==2
    s=radii(np.array([4,1,9,4]),5,9,3)
    assert s['fits'] and s['fine_strictly_inside']==3
    return dict(control=True)


def mesh_distance2(h, centre):
    mesh_min=np.full(6,np.inf)
    for l in range(8,14):
        g=h[f'amr/level_{l}']
        for start in range(0,len(g['xg_1']),32768):
            sl=slice(start,start+32768)
            i=np.flatnonzero(g['son_flag'][start*8:sl.stop*8]==0)
            if not len(i):continue
            par=grid_parent_coordinates(np.column_stack([g[f'xg_{k}'][sl] for k in (1,2,3)]),l)
            x=(2*par[i//8]+CHILD_BITS[i%8]+.5)/2**l
            mesh_min[l-8]=min(mesh_min[l-8],distance2(x,centre,.5/2**l).min())
    return mesh_min


def run(mode, *, site='l_PP', common=None):
    target=json.loads(Path('target.json').read_text())
    assert target['site']==site and site in ('l_PP','q_PP')
    centre=np.asarray(target['shifted_box'])
    np.testing.assert_array_equal(centre,((np.array(target['original_xyz'])+target['shift_xyz'])%256+.5)/256)
    first=json.loads(Path('first.json').read_text())
    expected=np.array([first['particles_by_initial_level'][str(l)] for l in range(8,15)])
    assert (expected>0).all() and expected.sum()==first.get('total_cdm',expected.sum())
    assert expected @ (8**np.arange(6,-1,-1))==8**14
    path=Path('run/output_00001/data_00001.h5')
    with h5py.File(path) as h:
        def attr(k):
            return np.asarray(h['header'].attrs[k]).item()
        a,box,h0,om,ob=[attr(k) for k in ('aexp','boxlen_ini','h0','omega_m','omega_b')]
        np.testing.assert_allclose(a,{'early':.01007596192292711,'zoom':.02000715729523397}[mode],rtol=1e-10,atol=0)
        np.testing.assert_allclose([box,h0,om,ob],[100,67.36,.315,.0493017],rtol=1e-6)
        units=physical_units(path,a,box,h0,om)
        dm=1-ob/om
        p=h['particles']
        assert len(p['mass'])==expected.sum()
        fine=np.empty(expected[-1])
        counts=np.zeros_like(expected)
        particle_min=np.full(6,np.inf)
        for start in range(0,len(p['mass']),262144):
            sl=slice(start,start+262144)
            m=p['mass'][sl]
            assert (p['ptypep'][sl]==0).all() and np.isfinite(m).all() and m.min()>0
            lev=np.rint(np.log2(dm/m)/3).astype(int)
            assert lev.min()>=8 and lev.max()<=14
            np.testing.assert_allclose(m,dm*8.**(-lev),rtol=1e-6,atol=0)
            x=np.column_stack([p[f'x_{j}'][sl] for j in (1,2,3)])
            assert x.min()>=0 and x.max()<1
            d=distance2(x,centre)
            part=d[lev==14]
            fine[counts[-1]:counts[-1]+len(part)]=part
            counts+=np.bincount(lev-8,minlength=7)
            for l in range(8,14):
                particle_min[l-8]=min(particle_min[l-8],d[lev==l].min(initial=np.inf))
        np.testing.assert_array_equal(counts,expected)
        mesh_min=mesh_distance2(h, centre)
        if common is not None:
            # The fixed aperture is specified before inspecting the CDM distribution.
            r, q_mesh2 = common
            assert 0 < r < .5 and 0 < q_mesh2 < np.inf
            result=radii(fine, particle_min.min(), min(mesh_min.min(), q_mesh2), 1_000_000)
            result.update(r_coarse_leaf_l=float(np.sqrt(mesh_min.min())),
                          r_coarse_leaf_q=float(np.sqrt(q_mesh2)),
                          fixed_inside_clear=bool(r < result['r_clear']),
                          fixed_fine_count=int(np.count_nonzero(fine<=r*r)),
                          fine_particle_msun=dm*8.**(-14)*units.mass_msun,
                          initial_class_counts=counts.tolist())
            return result
        result=radii(fine,particle_min.min(),mesh_min.min(),1_000_000)
        lengths={k:v for k,v in result.items() if k.startswith('r_')}
        return dict(mode=mode,aexp=a,centre=centre.tolist(),total_fine=len(fine),
                    fine_strictly_inside=result['fine_strictly_inside'],fits=result['fits'],
                    proper_kpc={k:v*units.box_kpc for k,v in lengths.items()},
                    comoving_mpc_h={k:v*box for k,v in lengths.items()},
                    limiting_particle_level=int(particle_min.argmin()+8),
                    limiting_leaf_level=int(mesh_min.argmin()+8))


if __name__ == '__main__':
    result=test()
    if sys.argv[1]!='test':
        result=run(sys.argv[1])
    print(json.dumps(result,indent=2,allow_nan=False))
