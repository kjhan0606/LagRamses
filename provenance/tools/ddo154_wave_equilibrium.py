"""DDO 154 spherical wave-core reference with fixed stellar, gas and halo sources."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import brentq
from scipy.special import roots_legendre

from ngc2403_matched_soliton import SOLITON_SHAPE, nfw_halo
from rar_ring_projection import G, KPC

M22 = 1.0
HBAR_OVER_M = 1.054571817e-34 / (M22 * 1e-22 * 1.782661921e-36) / (KPC * 1e3)
MYR_TO_INTERNAL = 1.e6 * 365.25 * 86400 / (KPC / 1e3)
CHECKPOINTS_MYR = (0, 20, 40, 80)
GRIDS = ((12, .025, .025), (12, .0125, .0125), (18, .0125, .0125))


def disk_mass(radii, profile, height, taper=None, *, order=12):
    """Integrate a cylindrical exponential disk over spheres, splitting at profile knots."""
    nodes, weights = roots_legendre(order)
    # Substitution R=r*sin(t) resolves the square root at the spherical edge.
    knots = profile[:, 0]
    mass = []
    for r in radii:
        breaks = np.r_[0., np.arcsin(knots[(knots > 0) & (knots < r)] / r), np.pi / 2]
        width = .5 * np.diff(breaks)
        theta = .5 * (breaks[:-1] + breaks[1:])[:, None] + width[:, None]*nodes
        cos = np.cos(theta)
        cyl = r*np.sin(theta)
        sigma = np.interp(cyl, *profile.T, right=0. if taper is None else profile[-1, 1])
        if taper is not None:
            low, high = taper
            sigma *= np.clip((high-cyl)/(high-low), 0, 1)
        integral = cyl*sigma*r*cos*(-np.expm1(-r*cos/height))
        mass.append(2*np.pi*np.sum(integral*width[:, None]*weights))
    return np.asarray(mass)


def disk_potential(r, profile, height, taper=None):
    mass = disk_mass(r, profile, height, taper)
    radial_force = G*mass/r**2
    potential_r = cumulative_trapezoid(radial_force, r, initial=0.)
    return potential_r - potential_r[-1] - G*mass[-1]/r[-1], mass


def exterior_halo(r, halo, join):
    mass, density, scale = nfw_halo(halo)
    upper = halo["r200c_kpc"]
    low = np.clip(r, join, upper)
    rho_scale = float(density(scale))*4
    shells = 4*np.pi*rho_scale*scale**2*(1/(1+low/scale)-1/(1+upper/scale))
    return -G*((mass(low)-mass(join))/r + shells)


def wave_potential(r, distribution):
    interior = np.cumsum(distribution)
    shells = distribution/r
    outer = np.cumsum(shells[::-1])[::-1]-shells
    return -G*(interior/r + outer)


def stationary(r, dr, source, mass, initial, *, self_weight=1.):
    kinetic = .5*(HBAR_OVER_M/dr)**2
    off = np.full(len(r)-1, -kinetic)
    shape = initial / np.linalg.norm(initial)
    for iteration in range(1, 501):
        potential = wave_potential(r, self_weight*mass*shape**2) + source
        eig, vectors = eigh_tridiagonal(2*kinetic+potential, off, select="i", select_range=(0, 0))
        candidate = vectors[:, 0]
        candidate *= np.sign(candidate @ shape)
        error = np.linalg.norm(candidate-shape)
        if error < 2e-11:
            profile = candidate
            break
        shape = .6*candidate + .4*shape
        shape /= np.linalg.norm(shape)
    else:
        raise RuntimeError("Stationary wave iteration failed to converge")
    potential = wave_potential(r, self_weight*mass*profile**2) + source
    action = (2*kinetic+potential)*profile
    action[:-1] -= kinetic*profile[1:]
    action[1:] -= kinetic*profile[:-1]
    residual = np.linalg.norm(action-eig[0]*profile) / max(1., np.ptp(potential))
    if residual > 1e-9 or eig[0] >= source[-1] or np.min(profile) < -1e-13:
        raise ValueError("Expected a resolved bound nodeless ground state")
    return profile, dict(iterations=iteration, energy_kms2=float(eig[0]), equation_residual=float(residual))


def evolve(r, dr, source, mass, wave, dt_myr):
    dt = dt_myr*MYR_TO_INTERNAL
    hops = .25j*dt*HBAR_OVER_M/dr**2
    matrix = np.zeros((3, len(r)), dtype=complex)
    matrix[0,1:], matrix[1], matrix[2,:-1] = -hops, 1+2*hops, -hops
    wave = wave.astype(complex)
    report = {0: np.abs(wave)**2}
    max_norm_error = 0.
    steps_per_twenty = round(20/dt_myr)
    if not np.isclose(steps_per_twenty*dt_myr, 20, rtol=0, atol=1e-12):
        raise ValueError("Time step does not reach the output epochs exactly")
    for step in range(1, 4*steps_per_twenty+1):
        wave *= np.exp(-.5j*dt/HBAR_OVER_M*(wave_potential(r, mass*np.abs(wave)**2)+source))
        right = (1-2*hops)*wave
        right[1:] += hops*wave[:-1]
        right[:-1] += hops*wave[1:]
        wave = solve_banded((1, 1), matrix, right, check_finite=False)
        wave *= np.exp(-.5j*dt/HBAR_OVER_M*(wave_potential(r, mass*np.abs(wave)**2)+source))
        probability = np.abs(wave)**2
        max_norm_error = max(max_norm_error, abs(probability.sum()-1))
        if step % steps_per_twenty == 0 and step//steps_per_twenty*20 in CHECKPOINTS_MYR:
            report[step//steps_per_twenty*20] = probability
    if max_norm_error > 1e-9 or not all(np.isfinite(x).all() for x in report.values()):
        raise ValueError("Wave evolution failed mass or finite-value check")
    return report, max_norm_error


def enclosed(r, density, queries):
    # The cell weights live on centred shells whose faces are half a step away.
    return np.interp(queries, np.r_[0., r+.5*r[0]], np.r_[0., np.cumsum(density)])


def shape_diagnostics(r, probability, mass, join):
    rho = mass*probability/(4*np.pi*r**2*r[0])
    central = np.polynomial.polynomial.polyfit(r[:4]**2, rho[:4], 2)[0]
    i = np.flatnonzero(rho < central/2)[0]
    core = np.interp(central/2, rho[[i, i-1]], r[[i, i-1]])
    return dict(core_kpc=float(core), rho_c_msun_kpc3=float(central),
                mass_at_join_msun=float(enclosed(r,mass*probability,join)),
                outer_quarter_mass_fraction=float(probability[r>.75*r[-1]].sum()))


def run(compensated=False):
    registered = json.loads(Path("comparison.json").read_text())
    contract = json.loads(Path("source_contract.json").read_text())
    selected_fields = {}
    with Path("rings.csv").open() as inputs:
        for row in csv.DictReader(inputs):
            if row["model"] == "m22_1" and int(row["box_kpc"]) == 64 and int(row["mesh"]) == 1024:
                key = row["anchor"],float(row["gas_height_kpc"])
                selected_fields.setdefault(key,[]).append([float(row[k]) for k in
                    ("radius_kpc","vbar","vnfw","vsoliton","vqumond")])
    length = contract["unit_length_cm"]/(100*KPC)
    conversion = 1.e6/contract["surface_density_to_code_per_msun_pc2"]
    star, gas = [np.loadtxt(f"{name}_profile_code.dat", skiprows=1)*[length, conversion]
                 for name in ("star", "hi")]
    gas_taper = tuple(length*contract[f"gas_taper_{end}_code"] for end in ("start", "end"))
    info, ring_rows, seeds = [], [], []
    for box, dr, dt in GRIDS:
        r = np.arange(1, round(box/dr))*dr
        star_phi, star_mass = disk_potential(r,star,length*contract["star_exp_scaleheight_code"])
        np.testing.assert_allclose(star_mass[-1],contract["stellar_mass_msun"],rtol=2e-5)
        for index, (anchor, halo) in enumerate(registered["halos"].items()):
            matched = registered["models"][anchor]["m22_1"]
            rc, join, required = (matched[k] for k in ("core_kpc","join_kpc","nfw_inner_mass_msun"))
            halo_phi = exterior_halo(r,halo,join)
            seed = r*(1+SOLITON_SHAPE*(r/rc)**2)**-4

            def match_mass(total):
                wave, _ = stationary(r,dr,halo_phi,total,seed)
                return enclosed(r,total*wave**2,join)/required-1

            mass = brentq(match_mass,required,3*required,xtol=1e-5)
            reference, reference_audit = stationary(r,dr,halo_phi,mass,seed)
            initial_summary = shape_diagnostics(r,reference**2,mass,join)
            np.testing.assert_allclose(initial_summary["mass_at_join_msun"],required,rtol=1e-9)
            for height in (.2,.65):
                gas_phi, gas_mass = disk_potential(r,gas,height,gas_taper)
                np.testing.assert_allclose(gas_mass[-1],contract["gas_mass_msun_including_helium"],rtol=1e-4)
                if index == 0:
                    check = disk_mass(r[::47],gas,height,gas_taper,order=24)
                    np.testing.assert_allclose(check,gas_mass[::47],rtol=2e-6,atol=1)
                source = halo_phi+star_phi+gas_phi
                field = np.array(selected_fields[anchor,height])
                q_r,vbar,vn,vstatic,vq = field.T
                mass_nfw, nfw_density, _ = nfw_halo(halo)
                fixed_envelope = np.maximum(0,mass_nfw(q_r)-required)
                reference_mass = mass
                density_test = None
                if compensated:
                    # The shell weight is the fraction inside the join. During
                    # the eigenproblem the tail potential cancels against the
                    # matching contribution to the spherical halo envelope.
                    inside = np.clip((join-r+.5*dr)/dr,0,1)

                    def overlap(total):
                        wave, _ = stationary(r,dr,source,total,reference,self_weight=inside)
                        return np.sum(inside*total*wave**2)/required-1

                    reference_mass = brentq(overlap,required,3*required,xtol=1e-5)
                    equilibrated, equilibrium_audit = stationary(r,dr,source,reference_mass,reference,
                                                                   self_weight=inside)
                    tail = (1-inside)*reference_mass*equilibrated**2
                    source = source-wave_potential(r,tail)
                    fixed_envelope -= enclosed(r,tail,q_r)
                    wave_density = reference_mass*equilibrated**2/(4*np.pi*r**2*dr)
                    centre_density = shape_diagnostics(r,equilibrated**2,reference_mass,join)["rho_c_msun_kpc3"]
                    exterior = r > join
                    ratio = wave_density[exterior]/nfw_density(r[exterior])
                    edge_wave = np.interp(join,r,wave_density)
                    edge_ratio = edge_wave/nfw_density(join)
                    maximum_ratio = max(edge_ratio,float(ratio.max()))
                    density_test = dict(maximum_wave_over_nfw_outside=maximum_ratio,
                                        wave_over_nfw_at_join=float(edge_ratio), nonnegative_envelope=bool(maximum_ratio <= 1))
                    if not density_test["nonnegative_envelope"]:
                        raise ValueError(f"No nonnegative compensated envelope for {anchor} and height {height}: {maximum_ratio}")
                    outer_rings = q_r > join
                    initial_dark = enclosed(r,reference_mass*equilibrated**2,q_r)+fixed_envelope
                    np.testing.assert_allclose(initial_dark[outer_rings],mass_nfw(q_r[outer_rings]),
                                               rtol=1e-9,atol=0)
                    if box == 18:
                        for rr, rho, background, potential in zip(
                                np.r_[0.,r,box], np.r_[centre_density,wave_density,0.],
                                np.r_[0.,exterior*(nfw_density(r)-wave_density),nfw_density(box)],
                                np.r_[source[0],source,source[-1]],strict=True):
                            seeds.append(dict(anchor=anchor,gas_height_kpc=height,radius_kpc=rr,
                                real_wave_sqrt_msun_kpc3=np.sqrt(rho),imaginary_wave_sqrt_msun_kpc3=0.,
                                fixed_envelope_density_msun_kpc3=background,external_potential_kms2=potential))
                    checks = (("stationary_compensated",equilibrated),)
                else:
                    equilibrated, equilibrium_audit = stationary(r,dr,source,mass,reference)
                    checks = (("stationary_with_baryons",equilibrated),("sudden_baryon_potential",reference))
                for label,wave in checks:
                    snapshots, norm_error = evolve(r,dr,source,reference_mass,wave,dt)
                    setting = dict(outer_radius_kpc=box,dr_kpc=dr,dt_myr=dt,anchor=anchor,
                                   gas_height_kpc=height,initialization=label)
                    states = []
                    for time, p in snapshots.items():
                        diag = shape_diagnostics(r,p,reference_mass,join)
                        dark_enclosed = enclosed(r,reference_mass*p,q_r)+fixed_envelope
                        v = np.sqrt(vbar**2+G*dark_enclosed/q_r)
                        states.append(dict(time_myr=time,**diag,innermost_speed_kms=float(v[0]),
                                           peak_speed_difference_from_prescribed=float(np.max(abs(v-vstatic)))))
                        for i,radius in enumerate(q_r):
                            ring_rows.append(dict(**setting,time_myr=time,radius_kpc=radius,
                                vwave=v[i],vbar=vbar[i],vnfw=vn[i],vprescribed=vstatic[i],vqumond=vq[i]))
                    info.append(dict(**setting,core_mass_msun=reference_mass,join_kpc=join,initial_reference=initial_summary,
                                     envelope_test=density_test,
                                     isolated_from_baryons=reference_audit,with_baryons=equilibrium_audit,
                                     norm_error=float(norm_error),states=states))
    if seeds:
        with Path("wave_seed.csv").open("x",newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(seeds[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(seeds)
    with Path("wave_report.json").open("x") as stream:
        json.dump(dict(m22=M22,hbar_over_m_kpc_kms=HBAR_OVER_M,compensated=compensated,cases=info),stream,indent=2,allow_nan=False)
        stream.write("\n")
    with Path("wave_rings.csv").open("x",newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(ring_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(ring_rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compensated", action="store_true")
    run(parser.parse_args().compensated)
