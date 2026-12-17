"""Create and verify a native lagRamses live-gas seed from the QUMOND column state."""
import argparse
import csv
import json
from pathlib import Path
import struct

import h5py
import numpy as np
from scipy import fft
from scipy.io import FortranFile

from analyze_qumond_spherical_reference import (discrete_phantom_density, fourth_order_force)

KPC_CM = 3.0856775814913673e21
MSUN_G = 1.98847e33
G_CGS = 6.67430e-8
BOX_KPC = 20.
UNIT_L = BOX_KPC*KPC_CM
UNIT_D = 1.e-24
UNIT_T = 1./np.sqrt(G_CGS*UNIT_D)
UNIT_V = UNIT_L/UNIT_T/1.e5
RHO_UNIT = UNIT_D*KPC_CM**3/MSUN_G
GAMMA = 5./3.
SMALLR = 1.e-9
AMBIENT_DISPERSION = 8.12


def block_mean(array,factor):
    n = len(array)//factor
    return array.reshape(n,factor,n,factor,n,factor).mean(axis=(1,3,5))


def reflect(array,axis):
    return np.concatenate(((-1. if axis else 1.)*array[::-1],array),axis=0)


def write_grafic(path,field,parity):
    n = len(field)
    full = 2*n
    header = struct.pack("<3i9f",full,full,full,1./full,0.,0.,0.,1.,.315,.685,67.36,.0493017)
    mark=lambda size: struct.pack("<i",size)
    with path.open("xb") as f:
        f.write(mark(len(header))+header+mark(len(header)))
        for k in range(full):
            z = n-1-k if k<n else k-n
            plane=field[:,:,z]
            plane=reflect(plane,parity=="x")
            plane=reflect(plane.T,parity=="y").T
            payload=np.asarray(plane.T,dtype="<f4").tobytes()
            f.write(mark(len(payload))+payload+mark(len(payload)))
    assert path.stat().st_size==56+full*(8+4*full**2)


def read_grafic(path,n):
    with FortranFile(path,"r") as stream:
        header=stream.read_record(np.uint8)
        assert header.size==48 and tuple(header[:12].view("<i4"))==(n,n,n)
        result=np.empty((n,n,n),dtype=np.float64)
        for k in range(n):
            result[:,:,k]=stream.read_reals("<f4").reshape(n,n).T
    return result


def prepare(state,level,model='qumond'):
    with np.load(state) as f:
        density=f["gas_density_msun_kpc3"].astype(float)
        pressure=f["gas_pressure_msun_kpc3_kms2"].astype(float)
        v2=f["rotation_squared_kms2"].astype(float)
        coords=f["vertical_coordinate_kpc"]
        wave=f["wave_real_sqrt_msun_kpc3"].astype(float) if model=="fdm" else None
    n = 2**(level-1)
    assert len(coords)%n==0 and density.shape==(len(coords),)*3
    factor=len(coords)//n
    fine_dx=coords[1]-coords[0]
    fine_volume=8.*fine_dx**3
    gas_mass=density.sum()*fine_volume
    below= density<SMALLR*RHO_UNIT
    floor_mass=float((SMALLR*RHO_UNIT-density[below]).sum()*fine_volume)
    invalid_mass=float(density[v2<0.].sum()*fine_volume)
    # The hydrostatic candidate has a small incompatible outer taper.
    # This first-step test places those cells at rest and records their mass.
    density=np.maximum(density,SMALLR*RHO_UNIT)
    pressure[below]=density[below]*AMBIENT_DISPERSION**2
    speed=np.sqrt(np.maximum(v2,0.))
    speed[below]=0.
    x,y=np.broadcast_arrays(coords[:,None],coords[None,:])
    radius=np.hypot(x,y)
    vx=-speed*y[:,:,None]/radius[:,:,None]
    vy=speed*x[:,:,None]/radius[:,:,None]
    energy=pressure/(GAMMA-1.)+.5*density*(vx*vx+vy*vy)
    rho=block_mean(density,factor)
    mx,my=(block_mean(density*v,factor) for v in (vx,vy))
    E=block_mean(energy,factor)
    vx,vy=mx/rho,my/rho
    p=(GAMMA-1.)*(E-.5*(mx*mx+my*my)/rho)
    assert np.all(p>0.) and np.all(np.isfinite(vx+vy+p))
    root=Path("ic")
    root.mkdir()
    fields=(("d",rho/RHO_UNIT,""),("u",vx/UNIT_V,"y"),("v",vy/UNIT_V,"x"),
            ("w",np.zeros_like(rho),""),("p",p/(RHO_UNIT*UNIT_V**2),""))
    for name,array,parity in fields:
        write_grafic(root/f"ic_{name}",array,parity)
    wave_mass_code=None
    if model=="fdm":
        wave_seed=wave
        if factor>1:
            sign=np.where(block_mean(wave,factor)>=0.,1.,-1.)
            wave_seed=sign*np.sqrt(block_mean(wave**2,factor))
        amplitude=wave_seed/np.sqrt(RHO_UNIT)
        write_grafic(root/"ic_psire",amplitude,"")
        write_grafic(root/"ic_psiim",np.zeros_like(amplitude),"")
        direct=read_grafic(root/"ic_psire",2*n)
        wave_mass_code=float(np.mean(direct**2))
        np.testing.assert_allclose(wave_mass_code,np.mean(wave**2)/RHO_UNIT,rtol=4.e-7,atol=0.)

    mesh=2*n
    actual=read_grafic(root/"ic_d",mesh)
    expected_mass=(gas_mass+floor_mass)/(RHO_UNIT*BOX_KPC**3)
    np.testing.assert_allclose(actual.mean(),expected_mass,rtol=3.e-7)
    # Preserve the stellar density profile, rescaling its code geometry.
    contract=json.loads(Path("source_contract.json").read_text())
    ratio=contract["unit_length_cm"]/UNIT_L
    for name in ("star","hi"):
        file=Path(f"{name}_profile_input.dat")
        tab=np.loadtxt(file,skiprows=1)*ratio
        if name=="hi":
            tab[:,1]=0.  # The gas is evolved, rather than also counted as fixed mass.
        with Path(f"{name}_profile_code.dat").open("x") as f:
            f.write(f"{len(tab)}\n")
            np.savetxt(f,tab,fmt="%.17e")
    parameters=[contract[k]*ratio for k in ("star_exp_scaleheight_code","gas_exp_scaleheight_code",
                                              "gas_taper_start_code","gas_taper_end_code")]
    nml=f"""&RUN_PARAMS
 cosmo=.false.
 hydro=.true.
 pic=.false.
 poisson=.true.
 static=.false.
 sink=.false.
 rt=.false.
 radiation_transport='none'
 use_mond={'.true.' if model=='qumond' else '.false.'}
 use_fftw=.true.
 use_fdm={'.true.' if model=='fdm' else '.false.'}
 gpu_fft=.false.
 gpu_hydro=.false.
 gpu_poisson=.false.
 nrestart=0
 nstepmax=1
 nsubcycle=1
 ncontrol=1
 nremap=0
 memory_balance=.false.
/
&INIT_PARAMS
 filetype='grafic'
 initfile(1)='ic'
/
&OUTPUT_PARAMS
 noutput=1
 aout=1.1
 tout=1.0d100
 foutput=1
 fbackup=1000000000
 outformat='hdf5'
/
&AMR_PARAMS
 levelmin={level}
 levelmax={level}
 boxlen=1.
 ngridtot={max(100000,int(1.7*mesh**3/8))}
 ngridmax_auto=.false.
 nparttot=1
/
&REFINE_PARAMS
 m_refine=-1.
/
&POISSON_PARAMS
 gravity_type={-5 if model=='qumond' else -7}
 gravity_params={','.join(f'{a:.17e}' for a in parameters)}
 abort_on_mg_nonconvergence=.true.
/
&MOND_PARAMS
 mond_type=1
 mond_mu_type=1
 a0_mond=1.2d-8
 use_bimond=.false.
/
&HYDRO_PARAMS
 gamma=1.6666666666666667
 smallr=1.e-9
 smallc=1.e-10
 courant_factor=0.25
 pressure_fix=.false.
 riemann='hllc'
/
&PHYSICS_PARAMS
 units_length={UNIT_L:.17e}
 units_density={UNIT_D:.17e}
 units_time={UNIT_T:.17e}
 cooling=.false.
 haardt_madau=.false.
 metal=.false.
 isothermal=.false.
 t_star=0.
 eps_star=0.
 jeans_ncells=0.
 neq_chem=.false.
 dust_mass_enabled=.false.
 yieldtablefilename='no_yield_table.dat'
/
&STELLAR_ENRICHMENT_PARAMS
 feedback_mode='legacy'
 use_h=.false., use_he=.false., use_c=.false., use_n=.false.
 use_ne=.false., use_mg=.false., use_si=.false., use_ca=.false., use_fe=.false.
 use_wind=.false., use_agb=.false., use_snii=.false., use_snia=.false., use_pisn=.false.
/
"""
    if model=="fdm":
        nml+="""&FDM_PARAMS
 m_axion=1.e-22
 fdm_split_order=2
 fdm_use_hjm=.false.
 fdm_direct_wave_ic=.true.
/
"""
    Path("effective.nml").write_text(nml)
    seed=dict(model=model,level=level,mesh=mesh,box_kpc=BOX_KPC,gas_mass_msun=gas_mass,
              wave_mass_code=wave_mass_code,
              floor_mass_msun=floor_mass,negative_rotation_candidate_mass_msun=invalid_mass,
              input_mass_code=float(actual.mean()),stellar_scale_height_code=parameters[0],
              time_unit_s=float(UNIT_T),density_unit_cgs=UNIT_D,length_unit_cm=UNIT_L)
    Path("seed.json").write_text(json.dumps(seed,indent=2,allow_nan=False)+"\n")


def stellar_density(mesh,seed):
    s=np.loadtxt("star_profile_code.dat",skiprows=1)
    dx=1./mesh
    x=(np.arange(mesh)+.5)*dx-.5
    rs=np.hypot(x[:,None],x[None,:])
    surface=np.interp(rs,*s.T,right=0.)
    height=seed["stellar_scale_height_code"]
    vertical=np.exp(-(abs(x)-dx/2.)/height)*(-np.expm1(-dx/height))/(2.*dx)
    return surface[:,:,None]*vertical


def read_live_fields(snapshot,model):
    # Reuse the same uniform AMR cell addresses for all saved fields.
    with h5py.File(snapshot,"r") as h:
        attrs=h["header"].attrs
        level=int(np.asarray(attrs["levelmin"]).item())
        assert int(np.asarray(attrs["nlevelmax"]).item())==level
        assert float(np.asarray(attrs["boxlen"]).item())==1.
        n=2**level
        amr=h[f"amr/level_{level}"]
        centres=np.column_stack([amr[f"xg_{axis}"][:] for axis in (1,2,3)])
        assert len(centres)*8==n**3 and not np.any(amr["son_flag"][:])
        base=np.rint(centres*n-1.).astype(np.int64)
        if not np.allclose(centres*n,base+1,rtol=0.,atol=1.e-10):
            raise ValueError("Invalid uniform oct centres")
        child=(np.arange(8)[:,None]>>np.arange(3))&1
        indices=(base[:,None,:]+child)%n
        flat=np.ravel_multi_index(indices.reshape(-1,3).T,(n,n,n))
        if not np.all(np.bincount(flat,minlength=n**3)==1):
            raise ValueError("Saved uniform cells do not tile the full mesh")
        def load(group,names):
            data=np.empty((len(names),n,n,n),dtype=float)
            table=h[f"{group}/level_{level}"]
            for field,name in zip(data,names,strict=True):
                field.ravel()[flat]=np.asarray(table[name]).reshape(-1)
                if not np.isfinite(field).all():
                    raise ValueError(f"Nonfinite saved field {name}")
            return data
        gas=load("hydro",tuple(f"uold_{i}" for i in range(1,6)))
        force=load("gravity",("f_1","f_2","f_3"))
        wave=load("gravity",("psi_re","psi_im")) if model=="fdm" else None
        time=float(np.asarray(attrs["time"]).item())
        step=int(np.asarray(attrs["nstep_coarse"]).item())
    return gas,force,wave,time,step


def fast_poisson(density,dx,workers):
    n=len(density)
    k=2.*np.pi*np.arange(n)/n
    kh=k[:n//2+1]
    symbol=2.*(np.cos(k[:,None,None])+np.cos(k[None,:,None])
              +np.cos(kh[None,None,:])-3.)
    spectrum=fft.rfftn(4.*np.pi*(density-density.mean()),workers=workers)
    symbol[0,0,0]=1.
    spectrum*=dx**2/symbol
    spectrum[0,0,0]=0.
    return fft.irfftn(spectrum,s=density.shape,workers=workers)


def force_reference(density,dx,a0,model,workers):
    newton=fourth_order_force(fast_poisson(density,dx,workers),dx)
    if model!="qumond":
        return newton
    phantom=discrete_phantom_density(newton,dx,a0)
    return fourth_order_force(fast_poisson(density+phantom,dx,workers),dx)


def verify(snapshot,workers=1):
    seed=json.loads(Path("seed.json").read_text())
    n=seed["mesh"]
    model=seed.get("model","qumond")
    gas,actual,saved_wave,time,step=read_live_fields(snapshot,model)
    rho=gas[0]
    energy=gas[4]-.5*np.sum(gas[1:4]**2,axis=0)/rho
    if np.any(rho<=0.) or np.any(energy<=0.):
        raise ValueError("Nonpositive evolved gas density or internal energy")
    initial=read_grafic(Path("ic/ic_d"),n)
    mass=float(rho.mean())
    np.testing.assert_allclose(mass,seed["input_mass_code"],rtol=2.e-6,atol=0.)
    star=stellar_density(n,seed)
    a0=1.2e-8*UNIT_T**2/UNIT_L
    errors={}
    halo=np.zeros_like(star)
    if model!="qumond":
        tab=np.loadtxt("halo_density_code.dat",skiprows=1)
        x=(np.arange(n)+.5)/n-.5
        radius=np.sqrt(x[:,None,None]**2+x[None,:,None]**2+x[None,None,:]**2)
        halo=np.interp(radius,*tab.T,right=0.)
    wave_mass_error=None
    wave_sources=(0.,0.)
    if model=="fdm":
        initial_wave=read_grafic(Path("ic/ic_psire"),n)**2+read_grafic(Path("ic/ic_psiim"),n)**2
        current_wave=np.sum(saved_wave**2,axis=0)
        wave_mass_error=float(current_wave.mean()/seed["wave_mass_code"]-1.)
        assert abs(wave_mass_error)<1.e-10
        wave_sources=(initial_wave,current_wave)
    for i,(name,field) in enumerate((("initial",initial),("saved",rho))):
        total=star+field+halo+wave_sources[i]
        reference=force_reference(total,1./n,a0,model,workers)
        errors[name]=float(np.sqrt(np.sum((actual-reference)**2)/np.sum(reference**2)))
    if min(errors.values())>0.02:
        raise RuntimeError(f"Native force does not match either first-step reference: {errors}")
    result=dict(model=model,wave_mass_relative_error=wave_mass_error,step=step,time_code=time,time_myr=time*UNIT_T/(1.e6*365.25*86400),
                gas_mass_code=mass,relative_mass_error=mass/seed["input_mass_code"]-1.,
                density_L1_fraction=float(abs(rho-initial).mean()/initial.mean()),
                min_density_code=float(rho.min()),min_internal_energy_code=float(energy.min()),
                force_relative_L2_errors=errors)
    Path("verified.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result)
    return gas, actual


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("prepare","verify"))
    p.add_argument("input",type=Path)
    p.add_argument("--level",type=int,choices=(7,8),default=7)
    p.add_argument("--model",choices=("qumond","nfw","fdm"),default="qumond")
    p.add_argument("--workers",type=int,default=1)
    args=p.parse_args()
    if args.mode=="prepare":
        prepare(args.input,args.level,args.model)
    else:
        verify(args.input,args.workers)
