"""Fixed NGC 2403 baryons with exact exterior NFW mass and a soliton interior."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from rar_ring_projection import G
from ngc2403_radial_contrast import contrast_weights, rms

CORES = (0.25, 0.5, 1.0, 2.0)
STELLAR_ML = (0.29, 0.41, 0.5, 0.7)
SOLITON_SHAPE = 0.091
SCALE_ACCELERATION = 1.2e-10


def read_inputs(root):
    digests = {name: digest for digest, name in
               (line.split() for line in (root/"results.sha256").read_text().splitlines())}
    arrays = []
    for name in ("halo.csv", "rings.csv"):
        path = root/name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digests[name]:
            raise ValueError(f"Input checksum failed for {name}")
        arrays.append(np.genfromtxt(path, names=True, delimiter=",", encoding="utf-8"))
    table, rings = arrays
    halo = table[(table["distance_mpc"] == 3.16) &
                 (table["stellar_offset_dex"] == 0) & (table["c_offset_dex"] == 0)]
    if len(halo) != 1:
        raise ValueError("Expected a single nominal photometric halo")
    return halo[0], rings


def nfw_factor(q):
    return np.log1p(q)-q/(1+q)


def nfw_halo(halo):
    mass = halo["dark_mass_in_r200c_msun"]
    scale = halo["r200c_kpc"]/halo["concentration"]
    rho_scale = mass/(4*np.pi*scale**3*nfw_factor(halo["concentration"]))
    def mass_nfw(r):
        return mass*nfw_factor(np.asarray(r)/scale)/nfw_factor(halo["concentration"])
    def rho_nfw(r):
        q = np.asarray(r)/scale
        return rho_scale/(q*(1+q)**2)
    return mass_nfw, rho_nfw, scale


def soliton_shape(y):
    return (1+SOLITON_SHAPE*y*y)**-8


def volume_shape(y):
    integral, _ = quad(lambda x: x*x*soliton_shape(x), 0, y, epsabs=1e-13, epsrel=1e-12)
    return integral


def matched_core(halo, rc):
    mass_nfw, rho_nfw, scale = nfw_halo(halo)
    def mass_mismatch(y):
        rt = rc*y
        rho0 = rho_nfw(rt)/soliton_shape(y)
        return (4*np.pi*rho0*rc**3*volume_shape(y))/mass_nfw(rt)-1
    # Apply the fitted profile only within Schive et al.'s stated range.
    candidates = np.linspace(1, 3, 257)
    values = [mass_mismatch(y) for y in candidates]
    brackets = [(a, b) for a, b, va, vb in zip(candidates[:-1], candidates[1:], values[:-1], values[1:], strict=True)
                if va <= 0 < vb]
    if len(brackets) != 1:
        return dict(core_kpc=rc, valid=False, candidate_brackets=len(brackets)), None
    y = brentq(mass_mismatch, *brackets[0], xtol=1e-13)
    rt = rc*y
    rho0 = float(rho_nfw(rt)/soliton_shape(y))
    mass_normalization = 4*np.pi*rho0*rc**3
    np.testing.assert_allclose(rho0*soliton_shape(y), rho_nfw(rt), rtol=1e-11, atol=0)
    np.testing.assert_allclose(mass_normalization*volume_shape(y), mass_nfw(rt), rtol=1e-11, atol=0)
    # Eq. (3) at a=1; Msun/pc^3 -> Msun/kpc^3.
    m22 = 0.1*np.sqrt(1.9e9/(rho0*rc**4))
    result = dict(core_kpc=rc, valid=True, join_kpc=rt, join_over_core=y,
                  central_density_msun_kpc3=rho0, m22_inferred_profile=float(m22),
                  nfw_inner_mass_msun=float(mass_nfw(rt)), soliton_core_mass_msun=mass_normalization*volume_shape(1),
                  log_density_slope_inside=-16*SOLITON_SHAPE*y*y/(1+SOLITON_SHAPE*y*y),
                  log_density_slope_outside=-1-2*rt/(scale+rt))
    def mass_model(radius):
        return np.array([mass_normalization*volume_shape(r/rc) if r < rt else mass_nfw(r) for r in radius])
    return result, mass_model


def compare(root, output):
    halo, rings = read_inputs(root)
    nfw, _, _ = nfw_halo(halo)
    choices = [matched_core(halo, rc) for rc in CORES]
    # Match the axion mass already used by the wave benchmarks without reading
    # the measured speeds or treating both particle mass and core size as free.
    def fiducial_mass_residual(rc):
        core, _ = matched_core(halo, rc)
        if not core["valid"]:
            raise ValueError("Could not bracket the benchmark axion mass with admissible solitons")
        return core["m22_inferred_profile"]-1.0
    rc_fiducial = brentq(fiducial_mass_residual, min(CORES), max(CORES), xtol=1e-12)
    fiducial = matched_core(halo, rc_fiducial)
    np.testing.assert_allclose(fiducial[0]["m22_inferred_profile"], 1, rtol=1e-10, atol=0)
    fiducial[0]["fiducial_m22"] = 1.0
    choices.append(fiducial)
    info = dict(scope="fixed-source NGC 2403 sensitivity at nominal geometry",
                profile_source="https://arxiv.org/abs/1407.7762",
                halo={key: float(halo[key]) for key in halo.dtype.names},
                cores=[case[0] for case in choices], cases=[])
    table = []
    for ml in STELLAR_ML:
        ring = np.sort(rings[rings["stellar_ml"] == ml], order="radius_kpc")
        r, obs, bar, qu, old, sigma, gbar = (ring[k] for k in
                ("radius_kpc", "vobs", "vbar", "vqumond", "vnfw", "sigma_vobs", "gbar_m_s2"))
        if len(r) != 64 or np.any(np.diff(r) <= 0) or np.min(gbar) <= 0:
            raise ValueError("Unexpected ring selection")
        np.testing.assert_allclose(np.sqrt(bar**2+G*nfw(r)/r), old, rtol=5e-12, atol=0)
        reference = gbar/(-np.expm1(-np.sqrt(gbar/SCALE_ACCELERATION)))
        required_mass = r*(obs**2-bar**2)/G
        required_minus = r*(np.maximum(0, obs-sigma)**2-bar**2)/G
        required_plus = r*((obs+sigma)**2-bar**2)/G
        for model, law in choices:
            if law is None:
                continue
            inside = r < model["join_kpc"]
            enclosed = law(r)
            speed = np.sqrt(bar**2+G*enclosed/r)
            np.testing.assert_allclose(speed[~inside], old[~inside], rtol=5e-12, atol=0)
            local = []
            for stride in (1, 2, 4):
                triplets, weights = contrast_weights(np.log10(r), stride)
                local_delta = np.sum(weights*(2*np.log10(speed/old))[triplets], axis=1)
                errors = 2*sigma/(np.log(10)*obs)
                local_sigma = np.sqrt(np.sum((weights*errors[triplets])**2, axis=1))
                local.append(dict(stride=stride, rms_fdm_minus_nfw_dex=rms(local_delta),
                                  centers_above_diagonal_error_kpc=r[triplets[np.abs(local_delta)>local_sigma,1]].tolist()))
            info["cases"].append(dict(stellar_ml=ml, core_kpc=model["core_kpc"], inner_rings=int(inside.sum()),
                                      max_speed_shift_from_nfw=float(max(abs(speed-old))),
                                      signed_peak_shift_from_nfw=float((speed-old)[np.argmax(abs(speed-old))]),
                                      rms_speed_error_observed={"soliton":rms(speed-obs), "nfw":rms(old-obs),
                                                                "qumond":rms(qu-obs)},
                                      physical_inversion_innermost=float(required_mass[0]),
                                      physical_inversion_outermost=float(required_mass[-1]),
                                      negative_required_mass_rings=int(np.sum(required_mass<0)),
                                      adjacent_decreases_required_mass=int(np.sum(np.diff(required_mass)<0)),
                                      local=local))
            for i in range(len(r)):
                residuals = [np.log10(gbar[i]*(v[i]/bar[i])**2/reference[i]) for v in (speed, old, qu, obs)]
                table.append((ml, model["core_kpc"], r[i], int(inside[i]), obs[i], sigma[i], bar[i], qu[i],
                              old[i], speed[i], gbar[i], enclosed[i], required_mass[i], required_minus[i],
                              required_plus[i], *residuals))
    if not table:
        raise ValueError("No admissible soliton matches")
    with (output/"rings.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("stellar_ml", "core_kpc", "radius_kpc", "inside_join", "vobs", "sigma_vobs", "vbar",
                         "vqumond", "vnfw", "vsoliton", "gbar_m_s2", "model_dark_mass_msun",
                         "required_dark_mass_msun", "required_mass_minus_1sigma", "required_mass_plus_1sigma",
                         "rar_soliton_dex", "rar_nfw_dex", "rar_qumond_dex", "rar_obs_dex"))
        writer.writerows(table)
    with (output/"comparison.json").open("x") as stream:
        json.dump(info, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    compare(args.input, args.output)
