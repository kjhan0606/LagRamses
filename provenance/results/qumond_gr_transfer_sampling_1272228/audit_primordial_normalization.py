#!/usr/bin/env python3
"""Audit the archived z=49 pair's LagMUSIC normalization against its CAMB inputs."""

import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from compare_table_nodes import TRANSFER_HASHES, parent_modes, read_transfer


H = 0.6736
N_S = 0.965
A_S = 2.1e-9
PIVOT = 0.05  # Mpc^-1
Z = 49
T_CMB = 2.7255  # K
N_EFF = 3.046
C_KM_S = 299792.458
PNORM = A_S * H**4 * (H / PIVOT) ** (N_S - 1) / (4 * np.pi)


def input_hashes(root, manifest_name, filenames):
    manifest = {}
    for item in (root / manifest_name).read_text().splitlines():
        digest, filename = item.split(maxsplit=1)
        manifest[root / filename] = digest
    hashes = {}
    for filename in filenames:
        path = root / filename
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != manifest[path]:
            raise ValueError(f"Archive checksum mismatch for {path}")
        hashes[filename] = digest
    return hashes


def transfer_at(k, table, column):
    x = np.log(table[:, 0])
    values = table[:, column]
    if np.all(values > 0):
        return np.exp(CubicSpline(x, np.log(values), bc_type="natural")(np.log(k)))
    return CubicSpline(x, values, bc_type="natural")(np.log(k))


def relative_power_error(prediction, reference):
    return float(np.linalg.norm(prediction - reference) / np.linalg.norm(reference))


def cmb_radiation_density():
    speed_of_light = C_KM_S * 1000
    gravitational_constant = 6.67430e-11
    stefan_boltzmann = 5.670374419e-8
    megaparsec_m = 3.085677581e22
    photon_mass_density = 4 * stefan_boltzmann * T_CMB**4 / speed_of_light**3
    critical_density = 3 * (100000 * H / megaparsec_m) ** 2 / (8 * np.pi * gravitational_constant)
    neutrino_multiplier = (7 / 8) * (4 / 11) ** (4 / 3) * N_EFF
    return float(photon_mass_density / critical_density * (1 + neutrino_multiplier))


def gauge_sensitivity(table, wave, multiplicity, target_vfact):
    if wave[0] < table[0, 0] or wave[-1] > table[-1, 0]:
        raise ValueError("Transfer table must cover every nonzero parent mode")
    synchronous_density = transfer_at(wave, table, 2)
    newtonian_cdm_velocity = transfer_at(wave, table, 10)
    # CAMB stores -k*sigma/H_conformal (and divides both columns by k^2).
    correction = 3 * (target_vfact / (C_KM_S * wave)) ** 2 * newtonian_cdm_velocity
    newtonian_density = synchronous_density + correction

    bands = []
    for lower, upper in ((0, 0.5), (0.5, 2), (2, 8), (8, 16), (16, 32),
                         (32, 56), (0, 56)):
        selected = (wave >= lower) & (wave < upper)
        mode_weight = multiplicity[selected] * wave[selected] ** N_S
        original_variance = np.dot(mode_weight, synchronous_density[selected] ** 2)
        delta_variance = np.dot(mode_weight, correction[selected] ** 2)
        variance = np.dot(mode_weight, newtonian_density[selected] ** 2)
        bands.append({
            "k_h_Mpc": [lower, upper],
            "mode_count": int(multiplicity[selected].sum()),
            "correction_rms_over_synchronous_rms": float(np.sqrt(delta_variance / original_variance)),
            "newtonian_over_synchronous_density_variance": float(variance / original_variance),
        })

    # Independently check the two Newtonian columns against the relative velocity
    # using only native tabulated points, prior to interpolation.
    native_band = (table[:, 0] >= wave[0]) & (table[:, 0] <= wave[-1])
    native = table[native_band]
    return {
        "fundamental_mode_density_correction_fraction": float(correction[0] / synchronous_density[0]),
        "relative_velocity_identity_l2_over_cdm_velocity": float(
            np.linalg.norm(native[:, 11] - native[:, 10] + C_KM_S * native[:, 0] * native[:, 12] / target_vfact)
            / np.linalg.norm(native[:, 10])
        ),
        "bands": bands,
    }


def audit_pair(root, model, transfer_name, wave, multiplicity):
    log_name = f"{model}_n256.conf_log.txt"
    power_name = f"work_{model}/input_powerspec.txt"
    hashes = input_hashes(root, "artifacts.sha256", (transfer_name, log_name, power_name))
    log = (root / log_name).read_text()
    cosmology = dict(re.findall(r"cosmology/(\w+)\s*=\s*(\S+)", log))
    pnorm = float(cosmology["pnorm"])
    vfact = float(cosmology["vfact"])
    omega_m = float(cosmology["Omega_m"])
    omega_r = cmb_radiation_density()
    a = 1 / (1 + Z)
    expansion = 100 * H * np.sqrt(omega_m / a**3 + omega_r / a**4 + 1 - omega_m - omega_r)
    target_vfact = a * expansion / H

    transfer = np.loadtxt(root / transfer_name)
    power = np.loadtxt(root / power_name)
    power = power[(power[:, 0] > transfer[0, 0]) & (power[:, 0] < transfer[-1, 0])]
    k = power[:, 0]
    density = pnorm * k**N_S * transfer_at(k, transfer, 2) ** 2
    velocity = pnorm * k**N_S * transfer_at(k, transfer, 11) ** 2
    return {
        "archive_sha256": hashes,
        "omega_m": omega_m,
        "music_pnorm": pnorm,
        "music_vfact_km_s_per_Mpc_h": vfact,
        "camb_H_km_s_Mpc": float(expansion),
        "target_vfact_km_s_per_Mpc_h": float(target_vfact),
        "vfact_scale": float(target_vfact / vfact),
        "legacy_over_primordial_density_power": float(pnorm / PNORM),
        "legacy_over_primordial_velocity_power": float(pnorm / PNORM * (vfact / target_vfact) ** 2),
        "music_diagnostic_rows": len(k),
        "music_diagnostic_k_h_Mpc": [float(k[0]), float(k[-1])],
        "music_diagnostic_relative_l2_density": relative_power_error(density, power[:, 3]),
        "music_diagnostic_relative_l2_velocity": relative_power_error(velocity, power[:, 4]),
        "gauge_sensitivity_256_cubed_in_25_Mpc_h": gauge_sensitivity(transfer, wave, multiplicity, target_vfact),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("dense_qumond_transfer", type=Path, help="dense_transfer.dat from Grammar job 1272226")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    wave, multiplicity = parent_modes()
    lcdm = audit_pair(args.archive, "lcdm", "lcdm_control_transfer_out_z49.dat", wave, multiplicity)
    qumond = audit_pair(args.archive, "qumond", "qumond_baryon_transfer_out_z49.dat", wave, multiplicity)
    dense_digest = TRANSFER_HASHES[1]
    dense_qumond = read_transfer(args.dense_qumond_transfer, dense_digest, columns=None)
    result = {
        "reference": {"z": Z, "h": H, "n_s": N_S, "A_s": A_S, "pivot_Mpc_inverse": PIVOT,
                      "T_CMB_K": T_CMB, "N_eff": N_EFF, "omega_r": cmb_radiation_density(),
                      "force_pnorm": float(PNORM)},
        "lcdm": lcdm,
        "qumond_baryon_only_gr": qumond,
        "dense_qumond_gr_gauge_sensitivity": {
            "transfer_sha256": dense_digest,
            **gauge_sensitivity(dense_qumond, wave, multiplicity, qumond["target_vfact_km_s_per_Mpc_h"]),
        },
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
