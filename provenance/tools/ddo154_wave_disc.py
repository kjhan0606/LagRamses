"""Compare a live DDO 154 wave in spherical and flattened fixed baryon potentials."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy import fft
from scipy.interpolate import PchipInterpolator

from ddo154_wave_equilibrium import HBAR_OVER_M, MYR_TO_INTERNAL, disk_mass, exterior_halo
from ngc2403_fr02_periodic_boxes import KPC_CM, disc_source, poisson, ring_speeds
from rar_ring_projection import G, KPC

GRIDS = ((20., 128, .5), (20., 256, .5), (25., 320, .5),
         (20., 384, .5), (20., 256, .25))
TIMES_MYR = (0, 20, 40, 80)
ANCHOR = "sparc_m_l_0p5"
HEIGHT = .2


def reflected_radius(n, ds):
    coordinate = (np.arange(n)+.5)*ds
    squared = coordinate**2
    return np.sqrt(squared[:,None,None]+squared[None,:,None]+squared[None,None,:]), coordinate


def radial_tail(radii, seed, join, wave_mass):
    # Reconstruct the outer wave-shell potential using the radial seed's quadrature.
    r = seed[1:-1,0]
    dr = r[0]
    shell_mass = 4*np.pi*r**2*seed[1:-1,1]**2*dr
    np.testing.assert_allclose(shell_mass.sum(),wave_mass,rtol=5e-12,atol=0)
    shell_mass *= np.clip((r+.5*dr-join)/dr,0,1)
    interior = np.cumsum(shell_mass)
    shell_over_r = shell_mass/r
    exterior = np.cumsum(shell_over_r[::-1])[::-1]-shell_over_r
    values = -G*(interior/r+exterior)
    return np.interp(radii,r,values,right=0.)-np.where(radii>r[-1],G*shell_mass.sum()/radii,0.)


def baryon_potentials(n, ds, r, stars, gas, contract, workers):
    length = contract["unit_length_cm"]/KPC_CM
    rho_unit = contract["unit_density_g_cm3"]*KPC_CM**3/1.98847e33
    density, masses = disc_source(stars,gas,contract,.5,n,dx=ds/length)
    phi_disc = poisson(density()*(G*rho_unit),workers,dx=ds)
    conversion = np.array([length,1.e6/contract["surface_density_to_code_per_msun_pc2"]])
    profile_r = np.arange(1,round(1.01*r.max()/.0125)+2)*.0125
    taper = tuple(contract[f"gas_taper_{edge}_code"]*length for edge in ("start","end"))
    heights = (contract["star_exp_scaleheight_code"]*length,HEIGHT)
    sphere = np.zeros_like(r)
    sphere_r = np.maximum(r,.025)
    # Build a spherical density with the same enclosed mass as each disk;
    # normalize the small Cartesian quadrature errors in the spherical control.
    for i,(profile,height) in enumerate(zip((stars,gas),heights,strict=True)):
        mass = disk_mass(profile_r,profile*conversion,height,taper if i==1 else None)
        derivative = PchipInterpolator(profile_r,mass).derivative()(sphere_r)
        rho = derivative/(4*np.pi*sphere_r**2)
        if np.min(rho) < -1e-8:
            raise ValueError("Negative spherical baryon density")
        rho = np.maximum(0.,rho)
        sphere += rho*masses[i]/(8*ds**3*rho.sum())
    phi_sphere = poisson(4*np.pi*G*sphere,workers,dx=ds)
    return dict(flattened=phi_disc,spherical=phi_sphere), masses


def evolve(psi, ds, r, coordinates, source, ring_r, join, mass, workers, dt_myr):
    shape = psi.shape
    mode = np.arange(shape[0])
    axis = 4*np.sin(np.pi*mode/(2*shape[0]))**2/ds**2
    laplacian = axis[:,None,None]+axis[None,:,None]+axis[None,None,:]
    kernel = np.exp(-.5j*HBAR_OVER_M*dt_myr*MYR_TO_INTERNAL*laplacian)
    kick = -.5j*dt_myr*MYR_TO_INTERNAL/HBAR_OVER_M
    dv = 8*ds**3
    wave = psi.astype(complex)
    step_count = round(TIMES_MYR[-1]/dt_myr)
    sampled = {round(t/dt_myr):t for t in TIMES_MYR}
    core = r<=1
    inside = r<=join
    in_plane_weights = np.broadcast_to(coordinates[:,None,None]**2,shape)[core]
    vertical_weights = np.broadcast_to(coordinates[None,None,:]**2,shape)[core]
    boundary = r>shape[0]*ds*.8
    series, speeds = [], []
    max_mass_error = 0.
    for step in range(step_count+1):
        rho = np.abs(wave)**2
        self_phi = poisson(4*np.pi*G*rho,workers,dx=ds)
        potential = source+self_phi
        mass_error = abs(dv*rho.sum()/mass-1)
        max_mass_error = max(max_mass_error,mass_error)
        if step in sampled:
            spectral = fft.dctn(wave,type=2,norm="ortho",workers=workers)
            energy = dv*(.5*HBAR_OVER_M**2*np.sum(laplacian*np.abs(spectral)**2)
                         +np.sum(rho*(source+.5*self_phi)))
            flatness = np.sqrt((rho[core]@vertical_weights)/(rho[core]@in_plane_weights))
            series.append(dict(time_myr=sampled[step],axis_ratio_within_1kpc=float(flatness),
                               wave_mass_inside_join_msun=float(dv*rho[inside].sum()),
                               outer_mass_fraction=float(dv*rho[boundary].sum()/mass),
                               total_energy_msun_kms2=float(energy)))
            speeds.append(ring_speeds(potential, ring_r, KPC_CM, KPC/1.e3, dx=ds))
        if step == step_count:
            break
        wave *= np.exp(kick*potential)
        wave = fft.dctn(wave,type=2,norm="ortho",overwrite_x=True,workers=workers)
        wave *= kernel
        wave = fft.idctn(wave,type=2,norm="ortho",overwrite_x=True,workers=workers)
        post = poisson(4*np.pi*G*np.abs(wave)**2,workers,dx=ds)
        wave *= np.exp(kick*(source+post))
    if max_mass_error>2e-11 or not np.isfinite(wave).all():
        raise ValueError("Wave mass or finite-value verification failed")
    return series, np.array(speeds), max_mass_error


def prepare(index,workers):
    box,n_full,dt_myr=GRIDS[index]
    ds=box/n_full
    n=n_full//2
    r, coordinate=reflected_radius(n,ds)
    radial=json.loads(Path("wave_report.json").read_text())
    case,=[c for c in radial["cases"] if c["anchor"]==ANCHOR and c["gas_height_kpc"]==HEIGHT
           and c["outer_radius_kpc"]==18 and c["initialization"]=="stationary_compensated"]
    mass,join=case["core_mass_msun"],case["join_kpc"]
    registered=json.loads(Path("comparison.json").read_text())
    halo=registered["halos"][ANCHOR]
    with Path("wave_seed.csv").open() as stream:
        seed=np.array([[float(a[k]) for k in ("radius_kpc","real_wave_sqrt_msun_kpc3")]
                       for a in csv.DictReader(stream)
                       if a["anchor"]==ANCHOR and float(a["gas_height_kpc"])==HEIGHT])
    with Path("radial_wave_rings.csv").open() as stream:
        field=np.array([[float(a[k]) for k in ("radius_kpc","vwave","vnfw")]
                       for a in csv.DictReader(stream)
                       if a["anchor"]==ANCHOR and float(a["gas_height_kpc"])==HEIGHT
                       and float(a["outer_radius_kpc"])==18 and float(a["time_myr"])==0])
    ring_r,reference,nfw=field.T
    np.testing.assert_array_less(ring_r, box/2-3*ds)
    contract=json.loads(Path("source_contract.json").read_text())
    np.testing.assert_allclose(contract["gas_exp_scaleheight_code"]*contract["unit_length_cm"]/KPC_CM,HEIGHT)
    stars,gas=[np.loadtxt(f"{k}_profile_code.dat",skiprows=1) for k in ("star","hi")]
    baryons,masses=baryon_potentials(n,ds,r,stars,gas,contract,workers)
    envelope=exterior_halo(r,halo,join)-radial_tail(r,seed,join,mass)
    psi=np.interp(r,*seed.T,right=0.)
    renormalization=np.sqrt(mass/(8*ds**3*np.sum(psi**2)))
    if abs(renormalization-1)>5e-4:
        raise ValueError("Unexpected mass error sampling the radial seed")
    psi *= renormalization
    return dict(box=box,n_full=n_full,dt_myr=dt_myr,ds=ds,r=r,
                coordinate=coordinate,mass=mass,join=join,ring_r=ring_r,
                reference=reference,nfw=nfw,baryons=baryons,masses=masses,
                envelope=envelope,psi=psi,renormalization=renormalization)


def run(index,workers):
    case = prepare(index,workers)
    box,n_full,dt_myr,ds = (case[k] for k in ("box","n_full","dt_myr","ds"))
    r,coordinate,mass,join,ring_r = (case[k] for k in ("r","coordinate","mass","join","ring_r"))
    psi,envelope,baryons = (case[k] for k in ("psi","envelope","baryons"))
    reference,nfw,masses,renormalization = (case[k] for k in ("reference","nfw","masses","renormalization"))
    summaries, velocities = {}, {}
    for name,phi in baryons.items():
        series,speed,error=evolve(psi,ds,r,coordinate,phi+envelope,ring_r,join,mass,workers,dt_myr)
        summaries[name]=dict(maximum_mass_fraction_error=error,series=series)
        velocities[name]=speed
        print(f"Finished {name} L={box:g} N={n_full}",flush=True)
    rows=[]
    for i,t in enumerate(TIMES_MYR):
        for j, radius in enumerate(ring_r):
            rows.append(dict(time_myr=t,radius_kpc=radius,spherical_kms=velocities["spherical"][i,j],
                             flattened_kms=velocities["flattened"][i,j],radial_reference_kms=reference[j],
                             nfw_reference_kms=nfw[j]))
    with Path("rings.csv").open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with Path("comparison_3d.json").open("x") as stream:
        json.dump(dict(box_kpc=box,full_mesh=n_full,cell_kpc=ds,time_step_myr=dt_myr,
                       seed_mass_msun=mass,seed_renormalization=renormalization,join_kpc=join,baryon_masses_msun=masses,
                       models=summaries),stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grid",type=int,choices=range(len(GRIDS)))
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    run(args.grid,args.workers)
