"""Construct gas columns in vertical equilibrium in three DDO 154 gravity models.

The observed dispersion is treated as an isotropic effective isothermal pressure
at each cylindrical radius. The stellar density and spherical dark envelope
remain prescribed. All three models share the same smooth gas columns.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import map_coordinates

from ddo154_wave_disc import ANCHOR, prepare
from ddo154_wave_relax import Relaxation
from ngc2403_fr02_periodic_boxes import KPC_CM, disc_source, phantom_rhs, poisson, ring_speeds
from ngc2403_matched_soliton import nfw_factor, nfw_halo
from rar_ring_projection import G, KPC

MODELS = ("nfw","qumond","fdm")
MAX_SWEEPS = 80
TOLERANCE = 2.e-5
A0 = 1.2e-8*(KPC_CM/1.e10)


def gas_columns(radius,obs,contract,ds):
    r = obs[:,0]*contract["distance_mpc"]*1000.*np.pi/648000.
    edge = contract["gas_last_annular_edge_kpc"]
    assert edge>r[-1] and np.all(obs[:,10]>0.) and np.all(obs[:,8]>0.)
    # Interpolate measured annular centres with a nonnegative smooth extension.
    sigma = PchipInterpolator(np.r_[0.,r,edge],np.r_[obs[0,10],obs[:,10],0.])
    column = np.where(radius<edge,sigma(np.minimum(radius,edge)),0.)
    assert column.min()>=0.
    # Keep the integrated observed gas mass, including helium, exactly fixed.
    mass = contract["gas_mass_msun_including_helium"]
    column *= mass/(4.*ds**2*column.sum())
    dispersion = PchipInterpolator(np.r_[0.,r],np.r_[obs[0,8],obs[:,8]])
    cs2 = dispersion(np.minimum(radius,r[-1]))**2
    return column,cs2,r


def gas_equilibrium(phi,column,cs2,ds):
    exponent = -(phi-phi.min(axis=2,keepdims=True))/cs2[:,:,None]
    weight = np.exp(exponent)
    rho = weight*(column/(2.*ds*weight.sum(axis=2)))[:,:,None]
    np.testing.assert_allclose(2.*ds*rho.sum(axis=2),column,rtol=2.e-13,atol=1.e-20)
    return rho


def radial_grad(field,ds,x,y,r):
    dx = np.empty_like(field)
    dy = np.empty_like(field)
    for axis,out in ((0,dx),(1,dy)):
        # Reflect the planar axes of the centred periodic octant.
        before = np.take(field,[0],axis=axis)
        after = np.take(field,[-1],axis=axis)
        pad = np.concatenate((before,field,after),axis=axis)
        out[:] = np.diff(pad,n=1,axis=axis).take(range(field.shape[axis]),axis=axis)
        out += np.diff(pad,n=1,axis=axis).take(range(1,field.shape[axis]+1),axis=axis)
        out /= 2.*ds
    dR = (dx*x[:,:,None]+dy*y[:,:,None])/r[:,:,None]
    dphi = (-dx*y[:,:,None]+dy*x[:,:,None])/r[:,:,None]
    return dR,dphi


def sample_rings(field,radii,ds):
    phi = 2.*np.pi*np.arange(64)/64.
    x = abs(radii[:,None]*np.cos(phi))/ds-.5
    y = abs(radii[:,None]*np.sin(phi))/ds-.5
    coords = [np.maximum(x,0.).ravel(),np.maximum(y,0.).ravel()]
    if field.ndim==2:
        return np.median(map_coordinates(field,coords,order=1,mode="nearest").reshape(len(radii),64),axis=1)
    return np.stack([sample_rings(field[:,:,z],radii,ds) for z in range(field.shape[2])],axis=1)


def periodic_halo_field(name,halo,case,rho_unit,workers):
    # Tabulate the same physical density that the native rho_ana reader uses.
    # The periodic images and mean-density subtraction replace the earlier
    # isolated analytical halo potential in this controlled native comparison.
    r=case["r"]
    box=case["box"]
    _,density,_=nfw_halo(halo)
    rgrid=np.unique(np.r_[0.,np.geomspace(1.e-5,.3,256),
                           np.linspace(.3,r.max()+case["ds"],3000)])
    if name=="fdm":
        join=case["join"]
        rgrid=np.unique(np.r_[rgrid[rgrid!=join],join-1.e-7,join+1.e-7])
    values=density(np.maximum(rgrid,1.e-5))
    values[rgrid>halo["r200c_kpc"]]=0.
    if name=="fdm":
        with Path("wave_seed.csv").open() as f:
            seed=np.array([[float(row[k]) for k in ("radius_kpc","real_wave_sqrt_msun_kpc3")]
                           for row in csv.DictReader(f)
                           if row["anchor"]==ANCHOR and float(row["gas_height_kpc"])==.2])
        wave=np.interp(rgrid,*seed.T,right=0.)
        outside=rgrid>join
        values[~outside]=0.
        values[outside]-=wave[outside]**2
    if np.any(values<0.) or not np.isfinite(values).all():
        raise ValueError("Fixed halo envelope has negative or invalid density")
    tab=np.column_stack((rgrid/box,values/rho_unit))
    assert len(tab)<=4096
    with Path("halo_density_code.dat").open("x") as f:
        f.write(f"{len(tab)}\n")
        np.savetxt(f,tab,fmt="%.17e")
    sampled=np.interp(r/box,*tab.T,right=0.)*rho_unit
    return poisson(4.*np.pi*G*sampled,workers,dx=case["ds"])


def main(index,workers,grid,periodic_halo=False):
    name = MODELS[index]
    case = prepare(grid,workers)
    ds,r,coords = (case[k] for k in ("ds","r","coordinate"))
    n = len(coords)
    x,y = np.broadcast_arrays(coords[:,None],coords[None,:])
    radius = np.hypot(x,y)
    contract = json.loads(Path("source_contract.json").read_text())
    obs = np.loadtxt("iorio.txt")
    column,cs2,radii = gas_columns(radius,obs,contract,ds)
    np.testing.assert_allclose(radii,case["ring_r"],rtol=1.e-13)
    stars,gas = (np.loadtxt(f"{k}_profile_code.dat",skiprows=1) for k in ("star","hi"))
    length = contract["unit_length_cm"]/KPC_CM
    rho_unit = contract["unit_density_g_cm3"]*KPC_CM**3/1.98847e33
    make_star,masses = disc_source(stars,gas* np.array([1.,0.]),contract,.5,n,dx=ds/length)
    star_rhs = G*rho_unit*make_star()
    obs_gas_mass = contract["gas_mass_msun_including_helium"]
    dv = 8.*ds**3
    z = coords[None,None,:]
    w = np.exp(-z/.2)
    gas_rho = column[:,:,None]*w/(2.*ds*w.sum())
    halo = json.loads(Path("comparison.json").read_text())["halos"][ANCHOR]
    _,_,scale = nfw_halo(halo)
    nfw = -G*halo["dark_mass_in_r200c_msun"]*np.log1p(r/scale)/(nfw_factor(halo["concentration"])*r)
    envelope = case["envelope"]
    if periodic_halo:
        if name=="qumond":
            raise ValueError("QUMOND uses no fixed dark halo")
        if name=="nfw":
            nfw=periodic_halo_field(name,halo,case,rho_unit,workers)
        else:
            envelope=periodic_halo_field(name,halo,case,rho_unit,workers)
    psi = case["psi"]
    history = []

    def gravity(density,wave):
        baryon_rhs = star_rhs+4.*np.pi*G*density
        bar = poisson(baryon_rhs.copy(),workers,dx=ds)
        if name=="qumond":
            phantom_rhs(bar,A0,baryon_rhs,dx=ds)
            return poisson(baryon_rhs,workers,dx=ds),bar,wave,0.
        if name=="nfw":
            return bar+nfw,bar,wave,0.
        solver = Relaxation(wave.shape,ds,bar+envelope,case["mass"],workers)
        wave,state,record = solver.run(wave)
        if not record[-1]["relative_residual"]<1.e-5:
            raise RuntimeError("FDM stationary residual exceeds tolerance")
        return state[-1],bar,wave,record[-1]["relative_residual"]

    for sweep in range(MAX_SWEEPS+1):
        total,bar,psi,wave_res = gravity(gas_rho,psi)
        candidate = gas_equilibrium(total,column,cs2,ds)
        error = dv*np.sum(abs(candidate-gas_rho))/obs_gas_mass
        history.append(dict(sweep=sweep,gas_L1_mass_residual=float(error),wave_relative_residual=float(wave_res)))
        print(name,"sweep",sweep,"gas residual",error,flush=True)
        if error<TOLERANCE or sweep==MAX_SWEEPS:
            break
        gas_rho = .5*(gas_rho+candidate)
    if error>=TOLERANCE or not np.isfinite(total).all():
        raise RuntimeError("Coupled vertical equilibrium not converged")
    np.testing.assert_allclose(dv*gas_rho.sum(),obs_gas_mass,rtol=2.e-13)
    pressure = gas_rho*cs2[:,:,None]
    gradR,gradAz = radial_grad(total,ds,x,y,radius)
    pR,pAz = radial_grad(pressure,ds,x,y,radius)
    active = gas_rho>1.e-8*gas_rho.max()
    pressure_R = np.divide(pR,gas_rho,out=np.zeros_like(pR),where=active)
    pressure_az = np.divide(pAz,gas_rho,out=np.zeros_like(pAz),where=active)
    v2 = radius[:,:,None]*(gradR+pressure_R)
    invalid = active & (v2<0.)
    invalid_mass = dv*gas_rho[invalid].sum()/obs_gas_mass
    invalid_observed_mass = dv*gas_rho[invalid & (radius[:,:,None]<=radii[-1])].sum()/obs_gas_mass
    mass_weighted_azimuth_error = np.sqrt(dv*np.sum(gas_rho*(gradAz+pressure_az)**2)/obs_gas_mass)
    ring_density = sample_rings(gas_rho,radii,ds)
    ring_v2 = sample_rings(v2[:,:,0],radii,ds)
    vc = ring_speeds(total,radii,KPC_CM,KPC/1.e3,dx=ds)
    vb = ring_speeds(bar,radii,KPC_CM,KPC/1.e3,dx=ds)
    rows=[]
    for i,R in enumerate(radii):
        density=ring_density[i]
        norm=density.sum()
        rows.append(dict(radius_kpc=float(R),arcsec=float(obs[i,0]),
                         surface_density_msun_pc2=float(2.*ds*norm/1.e6),
                         mean_abs_height_kpc=float(coords@density/norm),
                         rms_height_kpc=float(np.sqrt(coords**2@density/norm)),
                         edge_density_fraction=float(density[-1]/density[0]),
                         circular_speed_kms=float(vc[i]),baryon_vc_kms=float(vb[i]),
                         midplane_rotation_squared_kms2=float(ring_v2[i]),
                         dispersion_kms=float(obs[i,8]),published_rotation_kms=float(obs[i,2])))
    with Path("rings.csv").open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    # Octant arrays are compact initial-condition candidates. Negative v_phi^2 is retained.
    if grid==1:
        payload = dict(gas_density_msun_kpc3=gas_rho.astype("f4"),
                       gas_pressure_msun_kpc3_kms2=pressure.astype("f4"),
                       rotation_squared_kms2=v2.astype("f4"),
                       vertical_coordinate_kpc=coords)
        if name=="fdm":
            payload["wave_real_sqrt_msun_kpc3"]=psi.astype("f4")
        np.savez("equilibrium_octant.npz",**payload)
    result = dict(model=name,periodic_halo_density=periodic_halo,full_mesh=case["n_full"],box_kpc=case["box"],cell_kpc=ds,
                  total_gas_mass_msun=float(dv*gas_rho.sum()),stellar_mass_msun=float(masses[0]),
                  mass_fraction_negative_rotation_squared=float(invalid_mass),
                  mass_fraction_negative_rotation_squared_inside_native_radius=float(invalid_observed_mass),
                  mass_weighted_azimuthal_imbalance_kms2_per_kpc=float(mass_weighted_azimuth_error),
                  converged_history=history)
    with Path("equilibrium.json").open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("model",type=int,choices=range(len(MODELS)))
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--grid",type=int,choices=(1,2,3),default=1)
    p.add_argument("--periodic-halo",action="store_true")
    args=p.parse_args()
    main(args.model,args.workers,args.grid,args.periodic_halo)
