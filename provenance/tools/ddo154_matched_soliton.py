"""Sample the matched soliton comparison on DDO 154's native H I rings."""

import csv
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ddo154_reference_grid import GRIDS, UNITS_TIME_S, solve_disc, sources
from ngc2403_fr02_periodic_boxes import KPC_CM
from ngc2403_matched_soliton import CORES, SCALE_ACCELERATION, matched_core, nfw_halo
from rar_ring_projection import G

OBS_SHA = "203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853"


def soliton_models(halo):
    def mass_residual(core_kpc):
        model, _ = matched_core(halo, core_kpc)
        if not model["valid"]:
            raise ValueError("Benchmark axion mass is outside the admissible matching branch")
        return model["m22_inferred_profile"] - 1

    fiducial_radius = brentq(mass_residual, min(CORES), max(CORES), xtol=1e-12)
    radii = {"m22_1": fiducial_radius, **{f"rc_{rc:g}": rc for rc in CORES}}
    models = {name: matched_core(halo, rc) for name, rc in radii.items()}
    np.testing.assert_allclose(models["m22_1"][0]["m22_inferred_profile"], 1, rtol=1e-10, atol=0)
    return models


def run(root, workers):
    inputs = root / "inputs"
    contracts, anchors = sources(inputs)
    halo_data = json.loads((inputs / "halo.json").read_text())
    halos = {}
    models = {}
    for name, cases in anchors.items():
        case, = [c for c in cases if c["stellar_offset_dex"] == c["concentration_offset_dex"] == 0]
        halos[name] = dict(dark_mass_in_r200c_msun=case["dmo_m200c_msun"] * halo_data["dark_fraction_of_dmo_halo"],
                           r200c_kpc=case["r200c_kpc"], concentration=case["c200c"])
        models[name] = soliton_models(halos[name])

    obs_path = inputs / "iorio.txt"
    if hashlib.sha256(obs_path.read_bytes()).hexdigest() != OBS_SHA:
        raise ValueError("Unexpected Iorio data")
    angle, vrot, sigma_rot, vc, sigma_c = np.loadtxt(obs_path, usecols=(0, 2, 3, 6, 7), unpack=True)
    if np.any(np.diff(angle) <= 0) or not np.all(np.isfinite((vrot, sigma_rot, vc, sigma_c))):
        raise ValueError("Invalid observed ring sequence")
    radius = angle * halo_data["distance_mpc"] * 1000 * np.pi / 648000
    legacy = {(s["height_kpc"], s["box_kpc"], s["mesh"]): s for s in
              json.loads((inputs / "ring_fields.json").read_text())}
    star, gas = (np.loadtxt(inputs / name, skiprows=1) for name in ("star_profile_code.dat", "hi_profile_code.dat"))
    summary = dict(distance_mpc=halo_data["distance_mpc"], stellar_ml=0.5, native_beam_arcsec=15,
                   halos=halos, models={name: {k: m for k, (m, _) in branch.items()}
                                       for name, branch in models.items()}, grids=[], cases=[])
    rows = []
    for contract, (box, mesh) in product(contracts, GRIDS):
        height = 64 * contract["gas_exp_scaleheight_code"]
        reference = legacy[height, box, mesh]
        previous_r = np.asarray(reference["radii_kpc"])
        radii = np.r_[radius, previous_r]
        masses, combined_b, combined_q = solve_disc(star, gas, contract, .5, mesh // 2, radii,
                                                      UNITS_TIME_S, workers, dx=box / (64. * mesh))
        for field, key in ((combined_b, "baryon_kms"), (combined_q, "qumond_kms")):
            np.testing.assert_allclose(field[len(radius):], reference[key], rtol=5e-11, atol=0)
        vbar, vq = combined_b[:len(radius)], combined_q[:len(radius)]
        grid = dict(gas_height_kpc=height, box_kpc=box, mesh=mesh)
        summary["grids"].append(dict(**grid, stellar_mass_msun=masses[0], gas_mass_msun=masses[1]))
        gbar = vbar**2 * 1e8 / (radius * KPC_CM)
        gref = gbar / (-np.expm1(-np.sqrt(gbar / SCALE_ACCELERATION)))
        for anchor, cases in models.items():
            mass_nfw, _, _ = nfw_halo(halos[anchor])
            vn = np.sqrt(vbar**2 + G * mass_nfw(radius) / radius)
            for name, (model, law) in cases.items():
                if law is None:
                    continue
                inside = radius < model["join_kpc"]
                vs = np.sqrt(vbar**2 + G * law(radius) / radius)
                np.testing.assert_array_equal(vs[~inside], vn[~inside])
                shift = vs - vn
                peak = int(np.argmax(abs(shift)))
                summary["cases"].append(dict(**grid, anchor=anchor, model=name,
                    inside_arcsec=angle[inside].tolist(),
                    legacy_rings_inside=int(np.sum(previous_r < model["join_kpc"])),
                    peak_arcsec=float(angle[peak]), peak_shift_kms=float(shift[peak]),
                    peak_over_published_sigma=float(np.max(abs(shift) / sigma_c))))
                rar = [np.log10(gbar * (v / vbar)**2 / gref) for v in (vrot, vc, vq, vn, vs)]
                for i, r in enumerate(radius):
                    rows.append(dict(**grid, anchor=anchor, model=name, radius_kpc=r, arcsec=angle[i],
                        inside_join=int(inside[i]), vrot=vrot[i], sigma_rot=sigma_rot[i], vc=vc[i],
                        sigma_c=sigma_c[i], vbar=vbar[i], vqumond=vq[i], vnfw=vn[i], vsoliton=vs[i],
                        dv_soliton_nfw=shift[i], gbar_m_s2=gbar[i], rar_rotation_dex=rar[0][i],
                        rar_circular_dex=rar[1][i], rar_qumond_dex=rar[2][i], rar_nfw_dex=rar[3][i],
                        rar_soliton_dex=rar[4][i]))
    with (root / "rings.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (root / "comparison.json").open("x") as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    import os

    run(Path.cwd(), int(os.environ["SLURM_CPUS_PER_TASK"]))
