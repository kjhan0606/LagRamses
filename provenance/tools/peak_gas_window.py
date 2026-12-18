"""Newtonian difference of spherical means from gas in the outer sphere."""
from pathlib import Path
import json
import h5py
import numpy as np
from peak_force_kernel import kernel
from peak_aperture import centres
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates,CHILD_BITS
from ramses_snapshot_units import physical_units,M_PER_KPC

early=Path('early').is_dir()
norm=np.linalg.norm
radii=(365,729,1000)
def gas(b,k,epoch):
    dump=2 if not early and b=='q' and k==14 else 1
    file=Path(f'{b}{k}/output_{dump:05d}/data_{dump:05d}.h5')
    h=2**(14-k)
    width=68//h
    origin=8224//h
    rho=np.full((2*width,)*3,np.nan)
    with h5py.File(file) as f:
        def attr(key):
            return np.asarray(f['header'].attrs[key]).item()
        a,box,h0,om,ob=[attr(t) for t in ('aexp','boxlen_ini','h0','omega_m','omega_b')]
        np.testing.assert_allclose(a,epoch,rtol=1e-11,atol=0)
        lcdm=b=='l'
        np.testing.assert_allclose([box,h0,om,ob],[100,67.36,.315 if lcdm else .0493017,.0493017],rtol=1e-7,atol=0)
        step=json.loads(Path(f'l{k}/summary.json').read_text())['steps'] if lcdm else (8 if early else 160)
        assert attr('nstep_coarse')==step and attr('nlevelmax')==k+int(lcdm)
        assert file.with_name(f'info_{dump:05d}.txt').is_file()
        u=physical_units(file,a,box,h0,om)
        unit=1.5*om*a*u.box_kpc*M_PER_KPC/u.time_seconds**2/16384
        mesh=f[f'amr/level_{k}']
        field=f[f'hydro/level_{k}']
        count=0
        for start in range(0,len(mesh['xg_1']),65536):
            p=grid_parent_coordinates(np.column_stack([mesh[f'xg_{j}'][start:start+65536] for j in (1,2,3)]),k)
            sl=slice(start*8,(start+len(p))*8)
            i=np.flatnonzero(mesh['son_flag'][sl]==0)
            x=2*p[i//8]+CHILD_BITS[i%8]-origin+width
            keep=((x>=0)&(x<2*width)).all(1)
            if keep.any():
                v=field['uold_1'][sl][i[keep]]
                assert np.all(field['uold_18' if lcdm else 'uold_19'][sl][i[keep]]>.5*v)
                rho[tuple(x[keep].T)]=v
                count+=len(v)
        assert count==rho.size and np.isfinite(rho).all() and rho.min()>0
    return rho,unit,u.box_kpc*1000/16384

def window(rho,unit,dx,k):
    h=2**(14-k)
    outer=1458/dx
    n=int(np.ceil(outer/h))
    assert n*h+48<=68
    idx=np.indices((2*n,)*3).reshape(3,-1).T-n
    x=(idx+.5)*h
    d=norm(x,axis=1)
    weights=[]
    errors=[]
    for radius in radii:
        r=radius/dx
        w=(kernel(d,r)-kernel(d,outer))[:,None]*x*h**3/(4*np.pi)
        np.testing.assert_allclose(w.sum(0),0,atol=1e-13)
        # A linear density profile produces a quadratic force. Its analytic
        # compensated average is (outer^2-r^2)/22 times the density gradient.
        moment=x.T@w
        expected=(outer**2-r**2)/22
        errors.append(float(np.max(abs(moment/expected-np.eye(3)))))
        assert errors[-1]<.02
        weights.append(w)
    mat=np.hstack(weights)
    out=[]
    for p in centres:
        v=rho[tuple((idx+p//h+len(rho)//2).T)]
        out.append((v-v.mean())@mat)
    return unit*np.array(out).reshape(len(centres),3,3),errors

def compare(u,v):
    return dict(relative=norm(u-v)/norm(v),ratio=norm(u)/norm(v),
        median_angle=np.median(np.degrees(np.arctan2(norm(np.cross(u,v),axis=1),(u*v).sum(axis=1)))))
if __name__=='__main__':
    out={}
    archive={}
    for k in (13,14):
        stored={}
        direct={}
        for b in 'nq':
            src=Path('early' if early else b)
            meta=json.loads((src/'summary.json').read_text())
            stored[b]=np.load(src/'vectors.npz',allow_pickle=False)
            np.testing.assert_array_equal(stored[b]['centres'],centres)
            rho,unit,dx=gas(b,k,meta['epoch'])
            np.testing.assert_allclose(dx,meta['dx14_pc'][f'{b}{k}'],rtol=1e-10)
            direct[b],errors=window(rho,unit,dx,k)
            archive[f'{b}{k}']=direct[b]
        for j,r in enumerate(radii):
            gn,gq=[stored[b][f'{b}{k}_{r}'] for b in 'nq']
            dn,dq=[direct[b][:,j] for b in 'nq']
            out.setdefault(r,{})[k]=dict(linear_density_error=errors[j],
                reconstruction=compare(dn,gn),gas_change=compare(dq,dn),same_gas=compare(gq,dq),
                gas_change_over_gap=norm(dq-dn)/norm(gq-gn))
    np.savez_compressed('direct.npz',centres=centres,radii=radii,**archive)
    print(json.dumps(dict(epoch=meta['epoch'],inner_pc=out),indent=2,allow_nan=False))
