"""Audit a QUMOND parent restart and track baryonic density peaks at a later epoch."""
import argparse
from itertools import product
import json
from pathlib import Path
import re

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g434_matched_density import grafic_density
from g434_matched_thermal import N, refmap
from g434_parent_peak_registration import inspect as register, check_geometry
from g434_qumond_parent_target import peaks
from rar_zoom_source import leaf_grid


def audit(log,reference,mode,target,timestep=.085,expected_steps=1):
    text=log.read_text()
    if "Run completed" not in text or re.search(
            r"ERROR:|FATAL:|failed to converge|did not converge|NaN/Inf detected|MPI_ABORT",text,re.I):
        raise ValueError("Parent restart did not complete")
    for marker in ("RAR_QUMOND_RESTART_CLOCK_V1","HDF5: streaming restore with saved Hilbert ownership",
                   "RAR_COMPOSITE_MODEL_V1"):
        if marker not in text:
            raise ValueError(f"Missing restart receipt {marker}")
    fields=records(text,"RAR_QUMOND_PUBLICATION_V1",10)
    ends=records(text,"RAR_QUMOND_EVOLVE_END_V1",5)
    inventory=re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*","RAR_GLOBAL_INVENTORY_V1",text)
    endpoint=records(inventory,"RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
    start_step=reference.get("final_coarse_step",reference["steps"])
    if not len(ends) or len(fields)<2*len(ends)+1 or endpoint.shape!=(len(ends),33):
        raise ValueError("Incomplete synchronized parent steps")
    if not all(np.isfinite(a).all() for a in (fields,ends,endpoint)):
        raise ValueError("Nonfinite parent evolution diagnostic")
    epochs=np.arange(start_step,start_step+len(ends))
    np.testing.assert_array_equal(ends[:,0],epochs)
    np.testing.assert_array_equal(endpoint[:,0],epochs)
    np.testing.assert_array_equal(np.unique(fields[:,0]),epochs)
    np.testing.assert_allclose(ends[0,1],reference["time_final"],rtol=0.,atol=1e-11)
    np.testing.assert_allclose(fields[0,-1],reference["final_rms_force"],rtol=5e-8,atol=0.)
    np.testing.assert_allclose(ends[:,2]-ends[:,1],ends[:,3],rtol=0.,atol=1e-11)
    np.testing.assert_allclose(ends[1:,1],ends[:-1,2],rtol=0.,atol=1e-11)
    if np.any(ends[:,3]<=0.) or np.any(ends[:,3]>timestep+1e-12):
        raise ValueError("Parent timestep outside the registered cap")
    np.testing.assert_array_equal(fields[:,2],np.full(len(fields),N**3))
    np.testing.assert_array_equal(endpoint[:,21],np.full(len(ends),N**3))
    if np.max(abs(fields[:,5:7]))>1e-9 or np.max(abs(fields[:,7]))>1e-12:
        raise ValueError("Parent gravity residual or source normalization is invalid")
    # DM, sink clouds, duplicate/missing particle entries and other particle mass.
    if np.any(endpoint[:,[22,23,26,27,28,29,30,31,32]]) or np.any(endpoint[:,[3,7]]<=0.):
        raise ValueError("Unexpected particle type, sink, or invalid inventory")
    baryons=endpoint[:,3]+endpoint[:,25]
    initial_mass=reference["gas_mass_code"]+reference.get("stellar_mass_code",0.)
    np.testing.assert_allclose(baryons,initial_mass,rtol=3e-6,atol=0.)
    scales=np.r_[reference["aexp"],endpoint[:,1]]
    if np.any(np.diff(scales)<=0.):
        raise ValueError("Non-increasing parent scale factor")
    if mode=="gate":
        if len(ends)!=expected_steps:
            raise ValueError("Restart gate did not cover its specified number of steps")
    elif not scales[-2]<target<=scales[-1]:
        raise ValueError("Parent output does not contain the first target crossing")
    return dict(mode=mode,steps=len(ends),final_coarse_step=int(epochs[-1]+1),
                aexp=float(scales[-1]),leaves=N**3,time_start=float(ends[0,1]),
                time_final=float(ends[-1,2]),timestep_cap=timestep,min_dt=float(ends[:,3].min()),
                max_dt=float(ends[:,3].max()),
                maximum_relative_residual=float(np.max(abs(fields[:,5:7]))),
                final_rms_force=float(fields[-1,-1]),gas_mass_code=float(endpoint[-1,3]),
                stellar_mass_code=float(endpoint[-1,25]),stars=int(endpoint[-1,24]),sinks=0)


def deposit_stars(grid,pos,mass):
    n=len(grid)
    scaled=pos*n-.5
    low=np.floor(scaled).astype(int)
    frac=scaled-low
    for shift in product((0,1),repeat=3):
        offset=np.array(shift)
        cell=(low+offset)%n
        weight=np.prod(np.where(offset,frac,1.-frac),axis=1)*mass
        np.add.at(grid,tuple(cell.T),weight)


def check_deposition():
    grid=np.zeros((8,8,8))
    deposit_stars(grid,np.array([[0.,0.,0.],[.5/8,.5/8,.5/8]]),np.array([8.,2.]))
    np.testing.assert_allclose(grid.sum(),10.)
    assert grid[0,0,0]==3. and grid[7,7,7]==1.


def total_density(path,expected):
    with h5py.File(path,"r") as h:
        attrs=h["header"].attrs
        a,om,ob,h0,box=(float(np.asarray(attrs[k]).item()) for k in
                       ("aexp","omega_m","omega_b","h0","boxlen"))
        assert int(np.asarray(attrs["levelmin"]).item())==8 and box==1.
        assert int(np.asarray(attrs["nboundary"]).item())==0
        np.testing.assert_allclose(a,expected["aexp"],rtol=1e-10)
        mesh=leaf_grid(h,np.zeros(3,dtype=int),8,N)
        gas_mass=float(mesh.sum())
        stellar_mass=0.
        count=0
        if "particles" in h:
            part=h["particles"]
            count=len(part["mass"])
            for first in range(0,count,65536):
                sl=slice(first,first+65536)
                species=part["ptypep"][sl]
                mass=np.asarray(part["mass"][sl],float)
                pos=np.column_stack([part[f"x_{d}"][sl] for d in (1,2,3)])
                if np.any(species!=1) or np.any(mass<=0.) or not np.isfinite(mass).all() \
                        or not np.all((pos>=0.) & (pos<=1.)):
                    raise ValueError("Unexpected nonstellar or invalid parent particle")
                deposit_stars(mesh,pos,mass)
                stellar_mass+=mass.sum()
        np.testing.assert_allclose(gas_mass,expected["gas_mass_code"],rtol=3e-6,atol=1.e-10)
        np.testing.assert_allclose(stellar_mass,expected.get("stellar_mass_code",0.),
                                   rtol=3e-6,atol=1.e-10)
        assert count==expected["stars"]
        np.testing.assert_allclose(mesh.sum(),ob/om,rtol=3e-6,atol=0.)
    return mesh/(mesh.sum()/N**3)-1.,dict(aexp=a,omega_m=om,omega_b=ob,h0=h0)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("gate","target"))
    p.add_argument("log",type=Path)
    p.add_argument("prior_summary",type=Path)
    p.add_argument("--target",type=float,default=.05)
    p.add_argument("--timestep",type=float,default=.085)
    p.add_argument("--expected-steps",type=int,default=1)
    p.add_argument("--prior-snapshot",type=Path)
    p.add_argument("--snapshot",type=Path)
    p.add_argument("--ic",type=Path)
    p.add_argument("--mask",type=Path)
    args=p.parse_args()
    prior=json.loads(args.prior_summary.read_text())
    result=audit(args.log,prior,args.mode,args.target,args.timestep,args.expected_steps)
    if args.mode=="target":
        check_deposition()
        check_geometry()
        early,early_header=total_density(args.prior_snapshot,prior)
        late,late_header=total_density(args.snapshot,result)
        _,ic_header=grafic_density(args.ic)
        for key in ("omega_m","omega_b","h0"):
            np.testing.assert_allclose([early_header[key],late_header[key]],ic_header[key],rtol=2e-6)
        mask,_=refmap(args.mask)
        candidates=peaks(early,late,mask.astype(bool))
        registration=register(early,late,mask.astype(bool),candidates,
                              {**ic_header,"aexp":early_header["aexp"]})
        result["density_peaks"]=candidates
        result["peak_registration"]=registration
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
