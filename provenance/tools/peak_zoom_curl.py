"""Measure centred discrete curl of stored accelerations on L14 leaf stencils."""
import json
import sys
import h5py
import numpy as np
from scipy.ndimage import distance_transform_cdt
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates


def measure(f, mask, order=2):
    # Pad with missing cells so a full box face still has distance one.
    valid = np.isfinite(f).all(axis=0)
    dist = distance_transform_cdt(np.pad(valid, 1), metric='taxicab')[1:-1,1:-1,1:-1]
    assert not (mask & ~valid).any()
    assert order in (2,4)
    reach = order//2
    groups = {'edge': dist == reach+1, 'near': (dist >= reach+2) & (dist <= 5), 'core': dist >= 6}
    out = {}
    for name, use in groups.items():
        for tagged in (False, True):
            idx = np.flatnonzero(use & mask if tagged else use)
            if not idx.size:
                continue
            curl2 = grad2 = 0.
            for start in range(0, len(idx), 65536):
                pos = idx[start:start+65536]
                delta = np.array([np.prod(valid.shape[i+1:], dtype=int) for i in range(3)])
                a = f.reshape(3,-1)
                # First axis is acceleration component, second is derivative direction.
                jac = (a[:,pos+delta[:,None]] - a[:,pos-delta[:,None]]) / 2
                if order==4:
                    jac = (4./3.)*jac-(a[:,pos+2*delta[:,None]]-a[:,pos-2*delta[:,None]])/12.
                assert np.isfinite(jac).all()
                grad2 += (jac**2).sum()
                curl2 += ((jac-jac.transpose(1,0,2))**2).sum()/2
            assert grad2 > 0
            out[name + ('_tagged' if tagged else '')] = dict(
                cells=len(idx), curl_over_gradient=float(np.sqrt(curl2/grad2)),
                rms_curl_times_dx=float(np.sqrt(curl2/len(idx))),
                rms_gradient_times_dx=float(np.sqrt(grad2/len(idx))))
    assert sum(out[k]['cells'] for k in groups if k in out) == (dist>reach).sum()
    out.update(leaves=int(valid.sum()), missing_stencil=int(((dist<=reach)&valid).sum()),
               tagged=int(mask.sum()), tagged_missing_stencil=int(((dist<=reach)&mask).sum()))
    return out


def control():
    x,y,z = np.indices((18,19,20), dtype=float)
    mask = x>8
    pure = np.array([2*x+y, x+3*y, 4*z])
    rot = np.array([-y,x,0*z])
    for f, expected in [(pure,0.), (rot,np.sqrt(2))]:
        f[:,3,3,3] = np.nan
        tab = measure(f, mask)
        for name in ['edge','near','core','edge_tagged','near_tagged','core_tagged']:
            np.testing.assert_allclose(tab[name]['curl_over_gradient'], expected, atol=1.e-14)
        assert tab['missing_stencil']==18*19*20-16*17*18+6


def load_leaves(branch, path, field="gravity", level=14, expected_epoch=.01007596192292711):
    assert level in (13,14)
    assert field in ("gravity","velocity")
    assert branch in ('l','q')
    with h5py.File(path) as h:
        def attr(k):
            return np.asarray(h['header'].attrs[k]).item()
        np.testing.assert_allclose(attr('aexp'), expected_epoch, rtol=1e-10, atol=0)
        np.testing.assert_allclose(attr('omega_m'), .0493017 if branch=='q' else .315, rtol=1e-6)
        a,u,g = [h[k+f'/level_{level}'] for k in ('amr','hydro','gravity')]
        parent = grid_parent_coordinates(np.column_stack([a[f'xg_{k}'][:] for k in (1,2,3)]),level)
        origin = 2*parent.min(axis=0)
        parent -= origin//2
        shape = tuple(2*(parent.max(axis=0)+1))
        assert max(shape)<700 and np.prod(shape)<140_000_000
        f = np.full((3,)+shape,np.nan)
        mask = np.zeros(shape,bool)
        count = 0
        for start in range(0,len(parent),65536):
            sl = slice(start*8,(start+65536)*8)
            i = np.flatnonzero(a['son_flag'][sl]==0)
            pos = tuple((2*parent[start+i//8]+CHILD_BITS[i%8]).T)
            rho = u['uold_1'][sl][i]
            tag = u['uold_19' if branch=='q' else 'uold_18'][sl][i]
            assert np.isfinite(rho).all() and np.isfinite(tag).all() and (rho>0).all()
            mask[pos] = tag>.5*rho
            for j in range(3):
                if field=="gravity":
                    f[j][pos] = g[f'f_{j+1}'][sl][i]
                else:
                    f[j][pos] = u[f'uold_{j+2}'][sl][i]/rho
            count += len(i)
        assert np.isfinite(f).all(axis=0).sum()==count
        return f, mask, origin, attr('aexp')


def analyse(branch):
    f, mask, _, aexp = load_leaves(branch,'run/output_00001/data_00001.h5')
    data = measure(f,mask)
    assert data['tagged']>0 and 'core' in data
    wide = measure(f,mask,4)
    assert data['core']['cells']==wide['core']['cells']
    return dict(branch=branch,aexp=aexp,level=14,stats=data,fourth_order=wide)


def wave_control():
    i,j,k=np.indices((22,23,24),dtype=float)
    phi=np.sin(.3*i+.9*j-.6*k)
    for order in (2,4):
        def derivative(axis):
            v=(np.roll(phi,-1,axis)-np.roll(phi,1,axis))/2
            if order==4:
                v=(4./3.)*v-(np.roll(phi,-2,axis)-np.roll(phi,2,axis))/12
            return v
        f=np.stack([derivative(axis) for axis in range(3)])
        mask=np.ones(phi.shape,bool)
        assert measure(f,mask,order)['core']['curl_over_gradient']<1.e-13
        assert measure(f,mask,6-order)['core']['curl_over_gradient']>1.e-3


if __name__=='__main__':
    wave_control()
    control()
    print(json.dumps(analyse(sys.argv[1]) if sys.argv[1]!='test' else dict(control=True),
                     indent=2,allow_nan=False))
