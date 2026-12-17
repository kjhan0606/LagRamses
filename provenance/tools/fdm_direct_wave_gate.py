"""Check raw isolated complex amplitudes and the summed gas/star/halo/FDM force."""
import argparse
import json
from pathlib import Path
import struct

import h5py
import numpy as np

from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force, read_uniform_gravity_fields
from ddo154_live_qumond_seed import read_grafic

N=32
LEVEL=5
HEIGHT=.1


def fields():
    x=(np.arange(N)+.5)/N-.5
    a,b,c=np.meshgrid(x,x,x,indexing="ij")
    real=.7+.15*np.cos(2*np.pi*a)+.1*np.sin(4*np.pi*c)
    imag=-.25+.05*np.sin(2*np.pi*b)-.03*np.cos(2*np.pi*c)
    rho=.12+.02*np.sin(2*np.pi*a)*np.cos(2*np.pi*b)
    zero=np.zeros_like(rho)
    p=.03+.003*np.cos(2*np.pi*c)
    return dict(d=rho,u=zero,v=zero,w=zero,p=p,psire=real,psiim=imag)


def write_field(path,field):
    header=struct.pack("<3i9f",N,N,N,1./N,0.,0.,0.,1.,.315,.685,67.36,.0493017)
    marker=lambda size: struct.pack("<i",size)
    with path.open("xb") as out:
        out.write(marker(len(header))+header+marker(len(header)))
        for z in range(N):
            plane=np.asarray(field[:,:,z].T,dtype="<f4").tobytes()
            out.write(marker(len(plane))+plane+marker(len(plane)))


def prepare():
    root=Path("ic")
    root.mkdir()
    for name,field in fields().items():
        write_field(root/f"ic_{name}",field)
        np.testing.assert_equal(read_grafic(root/f"ic_{name}",N),field.astype("f4"))
    for name,table in (
        ("star_profile_code.dat",[[0.,.05],[.1,.04],[.2,.024],[.3,.015],[.4,0.],[.9,0.]]),
        ("hi_profile_code.dat",[[0.,0.],[.9,0.]]),
        ("halo_density_code.dat",[[0.,.8],[.1,.6],[.2,.3],[.35,.1],[.5,0.],[.9,0.]])):
        with Path(name).open("x") as f:
            f.write(f"{len(table)}\n")
            np.savetxt(f,table,fmt="%.17e")
    Path("effective.nml").write_text("""&RUN_PARAMS
 cosmo=.false.
 hydro=.true.
 pic=.false.
 poisson=.true.
 sink=.false.
 static=.false.
 rt=.false.
 radiation_transport='none'
 nrestart=0
 nstepmax=1
 ncontrol=1
 nsubcycle=1
 nremap=0
 use_fftw=.true.
 use_fdm=.true.
 use_mond=.false.
 gpu_fft=.false.
 gpu_poisson=.false.
 gpu_hydro=.false.
/
&OUTPUT_PARAMS
 noutput=2
 aout=1.1,1.1
 tout=0.,1.0d100
 foutput=1
 fbackup=1000000000
 outformat='hdf5'
/
&INIT_PARAMS
 filetype='grafic'
 initfile(1)='ic'
/
&AMR_PARAMS
 levelmin=5
 levelmax=5
 boxlen=1.
 ngridtot=16000
 ngridmax_auto=.false.
 nparttot=1
/
&REFINE_PARAMS
 m_refine=-1.
/
&POISSON_PARAMS
 gravity_type=-7
 gravity_params=0.1,0.1,0.4,0.5
 abort_on_mg_nonconvergence=.true.
/
&HYDRO_PARAMS
 gamma=1.6666666666666667
 smallr=1.e-9
 smallc=1.e-10
 courant_factor=0.25
 riemann='hllc'
 pressure_fix=.false.
/
&PHYSICS_PARAMS
 units_length=3.0856775814913673d22
 units_density=1.0d-24
 units_time=3.8707679655184575d15
 cooling=.false.
 haardt_madau=.false.
 metal=.false.
 t_star=0.
 eps_star=0.
 dust_mass_enabled=.false.
 yieldtablefilename='no_yield_table.dat'
/
&STELLAR_ENRICHMENT_PARAMS
 feedback_mode='legacy'
 use_h=.false., use_he=.false., use_c=.false., use_n=.false.
 use_ne=.false., use_mg=.false., use_si=.false., use_ca=.false., use_fe=.false.
 use_wind=.false., use_agb=.false., use_snii=.false., use_snia=.false., use_pisn=.false.
/
&FDM_PARAMS
 m_axion=1.e-22
 fdm_split_order=2
 fdm_use_hjm=.false.
 fdm_direct_wave_ic=.true.
/
""")


def fixed_density():
    x=(np.arange(N)+.5)/N-.5
    a,b,c=np.meshgrid(x,x,x,indexing="ij")
    R=np.hypot(a,b)
    r=np.sqrt(R*R+c*c)
    star=np.loadtxt("star_profile_code.dat",skiprows=1)
    halo=np.loadtxt("halo_density_code.dat",skiprows=1)
    vert=np.exp(-(abs(c)-.5/N)/HEIGHT)*(-np.expm1(-1./(N*HEIGHT)))/(2./N)
    return np.interp(R,*star.T,right=0.)*vert,np.interp(r,*halo.T,right=0.)


def verify():
    outputs=[Path(f"output_{i:05d}/data_{i:05d}.h5") for i in (1,2)]
    waves=[]
    gases=[]
    times=[]
    for i,p in enumerate(outputs):
        with h5py.File(p,"r") as h:
            attrs=h["header"].attrs
            assert int(np.asarray(attrs["nstep_coarse"]).item())==i
            times.append(float(np.asarray(attrs["time"]).item()))
        wave,_,_,_=read_uniform_gravity_fields(p,("psi_re","psi_im"))
        gas,_,_,_=read_uniform_gravity_fields(p,tuple(f"uold_{k}" for k in range(1,6)),group="hydro")
        assert np.all(gas[0]>0.) and np.all(gas[4]-.5*np.sum(gas[1:4]**2,axis=0)/gas[0]>0.)
        waves.append(wave)
        gases.append(gas)
    assert times[0]==0. and times[1]>0.
    for i,field in enumerate(("psire","psiim")):
        np.testing.assert_allclose(waves[0][i],read_grafic(Path("ic")/f"ic_{field}",N),rtol=0.,atol=1.e-12)
    np.testing.assert_allclose(gases[0][0],read_grafic(Path("ic/ic_d"),N),rtol=0.,atol=1.e-12)
    star,halo=fixed_density()
    rho=gases[0][0]+np.sum(waves[0]**2,axis=0)+star+halo
    reference=fourth_order_force(periodic_poisson(rho,1./N),1./N)
    force,_,_,_=read_uniform_gravity_fields(outputs[1],("f_1","f_2","f_3"))
    err=np.linalg.norm(force-reference)/np.linalg.norm(reference)
    assert err<2.e-6,err
    norm=[np.mean(np.sum(w**2,axis=0)) for w in waves]
    mass=[g[0].mean() for g in gases]
    np.testing.assert_allclose(norm[1],norm[0],rtol=1.e-10,atol=0.)
    np.testing.assert_allclose(mass[1],mass[0],rtol=1.e-10,atol=0.)
    wave_change=np.linalg.norm(waves[1]-waves[0])/np.linalg.norm(waves[0])
    assert wave_change>0.
    result=dict(initial_wave_mass=float(norm[0]),wave_mass_relative_error=float(norm[1]/norm[0]-1.),
                gas_mass_relative_error=float(mass[1]/mass[0]-1.),force_relative_L2_error=float(err),
                complex_wave_relative_change=float(wave_change),time_code=times[1])
    Path("verified.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("prepare","verify"))
    args=parser.parse_args()
    if args.mode=="prepare":
        prepare()
    else:
        verify()
