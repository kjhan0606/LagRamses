"""Re-solve the same endpoint mass maps on common periodic meshes."""
import json
from pathlib import Path

import h5py
import numpy as np

from peak_birth_fields import RUNS,ROOT,N,load,norm
from peak_uniform_force import forces

reference=json.loads(Path("reference.json").read_text())["early"]


def deposit(xyz,mass):
    # Exact volume overlap for a uniform cube of side two L7 cells.
    result=np.zeros((N,)*3)
    for centre,m in zip(xyz*N,mass,strict=True):
        lo=np.floor(centre).astype(int)-1
        j=lo[:,None]+np.arange(3)
        w=.5*(np.minimum(centre[:,None]+1,j+1)-np.maximum(centre[:,None]-1,j))
        assert w.min()>=0 and np.allclose(w.sum(1),1,rtol=0,atol=1e-13)
        result[np.ix_(*(j%N))]+=m*N**3*np.einsum("i,j,k->ijk",*w)
    np.testing.assert_allclose(result.mean(),mass.sum(),rtol=1e-12)
    return result


def restrict(arr,n):
    w=N//n
    return arr.reshape(*arr.shape[:-3],n,w,n,w,n,w).mean(axis=(-5,-3,-1))


def gap(x,y):
    return norm(x-y)/norm(y)


def project(x,depth):
    """Orthogonal volume projection onto one native tree's constant leaf fields."""
    out=np.empty_like(x)
    for level in np.unique(depth):
        n=2**int(level)
        w=N//n
        mask=depth==level
        xyz=np.nonzero(mask)
        out[:,mask]=restrict(x,n)[(slice(None),)+tuple(ax//w for ax in xyz)]
    np.testing.assert_allclose(out.mean(axis=(1,2,3)),x.mean(axis=(1,2,3)),atol=1e-16)
    np.testing.assert_allclose(norm(x)**2,norm(x-out)**2+norm(out)**2,rtol=1e-12)
    return out


def components(native0,native1,u0,u1,d0,d1):
    # The projected difference splits symmetrically into changes in source
    # fields at fixed geometry and changes in geometry at fixed source fields.
    mid=(u0+u1)*.5
    geometry=project(mid,d0)-project(mid,d1)
    source=.5*(project(u0-u1,d0)+project(u0-u1,d1))
    projected=project(u0,d0)-project(u1,d1)
    np.testing.assert_allclose(geometry+source,projected,rtol=1e-10,atol=1e-16)
    delta=native0-native1
    terms=dict(geometry=geometry,source=source,remainder=delta-projected)
    scale=norm(native1)
    result={k:dict(relative_norm=norm(t)/scale,
                   signed_projection=np.vdot(t,delta)/norm(delta)**2)
            for k,t in terms.items()}
    np.testing.assert_allclose(sum(t["signed_projection"] for t in result.values()),1.,atol=1e-12,rtol=0)
    return result


def compare(n):
    out=[]
    for i,steps in enumerate(RUNS):
        fields,depth,stats=load("early",steps)
        assert stats["sinks"]==0
        for key,value in stats.items():
            np.testing.assert_allclose(value,reference["endpoints"][i][key],rtol=1e-12)
        a,_,_,box,h0,om,_=stats["epoch"]
        with h5py.File(ROOT/f"peak_birth_release_{RUNS[steps]}"/"early/output_00001/data_00001.h5") as f:
            hdr=f["header"].attrs
            assert hdr["qumond_mu_type"].item()==hdr["qumond_mond_type"].item()==1
            np.testing.assert_allclose(np.ravel(hdr["qumond_accelerations"]),[1.2e-8,0,0,0],rtol=1e-6)
            p=f["particles"]
            pos=np.column_stack([p[f"x_{j}"][:] for j in (1,2,3)])
            assert np.all(p["identity"][:]>0)
            particles=deposit(pos,p["mass"][:])
        gas=restrict(fields[0],n)
        density=gas+restrict(particles,n)
        native=restrict(fields[2:],n)
        del particles,fields
        np.testing.assert_allclose(density.mean(),1.00000002424806,rtol=1e-11)
        # This executable links patch/cuRamses/units.f90.
        mpc=3.08e24
        unit=a*box/(h0/100)*mpc/(a*a*mpc/(h0*1e5))**2
        def solve(rho):
            newton,qumond,rn,rq=forces(1.5*om*a*(rho-rho.mean()),1.2e-8/unit)
            return qumond,newton,max(rn,rq)
        uniform,newton,resid=solve(density)
        gas_field,_,gas_res=solve(gas)
        row=dict(steps=steps,source_mass=density.mean(),a0_code=1.2e-8/unit,
                 max_residual=max(resid,gas_res),native_vs_uniform=gap(native,uniform),
                 omit_stars=gap(gas_field,uniform))
        now=[native,uniform,newton,gas_field]
        if n==N:
            averaged=project(uniform,depth)
            np.testing.assert_allclose(project(native,depth),native,rtol=1e-11,atol=1e-15)
            row["native_vs_cell_mean"]=gap(native,averaged)
            row["unresolved_fraction"]=gap(averaged,uniform)
            if i:
                row["decomposition"]=components(prev[0],native,prev[1],uniform,old_depth,depth)
            old_depth=depth
        if i:
            for label,sl in (("box",slice(None)),("centre",slice(n*7//16,n*9//16))):
                row[label]={}
                for name,x,y in zip(("native","common_qumond","common_newton","gas_qumond"),prev,now,strict=True):
                    row[label][name]=gap(x[:,sl,sl,sl],y[:,sl,sl,sl])
            if n==N:
                np.testing.assert_allclose(row["box"]["native"],reference["relative_errors"]["box"][i-1]["g"],rtol=1e-10)
        prev=now
        out.append(row)
    return out


# An origin-centred source must distribute equal mass across the eight neighbouring cells.
test=deposit(np.zeros((1,3)),np.ones(1))
assert np.count_nonzero(test)==8 and np.all(test[np.ix_(*([[0,-1]]*3))]==N**3/8)
del test
print(json.dumps({n:compare(n) for n in (64,128)},indent=2,allow_nan=False))
