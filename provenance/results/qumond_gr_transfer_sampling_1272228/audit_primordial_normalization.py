#!/usr/bin/env python3
"""Audit the archived z=49 pair's LagMUSIC normalization against its CAMB inputs."""

import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline


H = 0.6736
N_S = 0.965
A_S = 2.1e-9
PIVOT = 0.05  # Mpc^-1
Z = 49
T_CMB = 2.7255  # K
N_EFF = 3.046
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
    speed_of_light = 299792458.0
    gravitational_constant = 6.67430e-11
    stefan_boltzmann = 5.670374419e-8
    megaparsec_m = 3.085677581e22
    photon_mass_density = 4 * stefan_boltzmann * T_CMB**4 / speed_of_light**3
    critical_density = 3 * (100000 * H / megaparsec_m) ** 2 / (8 * np.pi * gravitational_constant)
    neutrino_multiplier = (7 / 8) * (4 / 11) ** (4 / 3) * N_EFF
    return float(photon_mass_density / critical_density * (1 + neutrino_multiplier))


def audit_pair(root, model, transfer_name):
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
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = {
        "reference": {"z": Z, "h": H, "n_s": N_S, "A_s": A_S, "pivot_Mpc_inverse": PIVOT,
                      "T_CMB_K": T_CMB, "N_eff": N_EFF, "omega_r": cmb_radiation_density(),
                      "force_pnorm": float(PNORM)},
        "lcdm": audit_pair(args.archive, "lcdm", "lcdm_control_transfer_out_z49.dat"),
        "qumond_baryon_only_gr": audit_pair(args.archive, "qumond", "qumond_baryon_transfer_out_z49.dat"),
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
