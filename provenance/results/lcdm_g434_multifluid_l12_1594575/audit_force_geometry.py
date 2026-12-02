#!/usr/bin/env python3
"""Translate the fixed-source RAR comparison scales to the zoom AMR grid."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def geometry(radii, source_radius, stellar_height, gas_height, box_kpc):
    region_radius = max(radii[-1], source_radius)
    half_height = 4 * max(stellar_height, gas_height)
    volume = math.pi * region_radius**2 * 2 * half_height
    levels = []
    for level in (12, 17, 18, 19, 20, 21):
        dx = box_kpc / 2**level
        levels.append({
            "level": level,
            "cell_kpc_at_z0": dx,
            "first_radius_in_cells": radii[0] / dx,
            "stellar_height_in_cells": stellar_height / dx,
            "gas_height_in_cells": gas_height / dx,
            "uniform_cylinder_oct_estimate": volume / (2 * dx) ** 3,
        })
    return {
        "compared_radius_kpc": [radii[0], radii[-1]],
        "compared_radius_count": len(radii),
        "stellar_height_kpc": stellar_height,
        "gas_height_kpc": gas_height,
        "cylinder_radius_kpc": region_radius,
        "cylinder_half_height_kpc": half_height,
        "levels": levels,
    }


def load_ngc_radii(path):
    with path.open(newline="") as stream:
        return sorted({float(row["radius_kpc"]) for row in csv.DictReader(stream)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ddo_rotation", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent
    inputs = {
        "music_config": folder / "music.conf",
        "ngc_rings": folder.parent / "ngc2403_fr02_boxes_20261118/box_size/rings.csv",
        "ngc_source": folder.parent / "rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json",
        "ddo_rotation": args.ddo_rotation,
        "ddo_source": folder.parent / "ddo154_fixed_source_inputs_20261202/source_contract.json",
    }
    config = dict(line.replace(" ", "").split("=", 1)
                  for line in inputs["music_config"].read_text().splitlines() if "=" in line)
    h = float(config["H0"]) / 100
    box_kpc = 1000 * float(config["boxlength"]) / h
    ic_level = int(config["levelmax"])
    initial_a = 1 / (1 + float(config["zstart"]))
    ngc = json.loads(inputs["ngc_source"].read_text())
    ddo = json.loads(inputs["ddo_source"].read_text())
    hashes = {key: hashlib.sha256(path.read_bytes()).hexdigest() for key, path in inputs.items()}
    if hashes["ddo_rotation"] != ddo["inputs_sha256"]["ddo154_onlinetab.txt"]:
        raise ValueError("Iorio rotation table does not match the fixed-source input")

    angles = [float(line.split()[0]) for line in args.ddo_rotation.read_text().splitlines()
              if line.strip() and not line.lstrip().startswith("#")]
    ddo_radii = [ddo["distance_mpc"] * 1000 * math.radians(angle / 3600) for angle in angles]
    ddo_box_kpc = 64.0
    ddo_result = geometry([r for r in ddo_radii if r >= 1], ddo["gas_last_annular_edge_kpc"],
                          ddo_box_kpc * ddo["star_exp_scaleheight_code"],
                          ddo_box_kpc * ddo["gas_exp_scaleheight_code"], box_kpc)
    ddo_result["innermost_uncut_iorio_radius_kpc"] = ddo_radii[0]
    result = {
        "input_sha256": hashes,
        "comoving_box_kpc": box_kpc,
        "ic_level": ic_level,
        "ic_scale_factor": initial_a,
        "ic_physical_cell_kpc": initial_a * box_kpc / 2**ic_level,
        "ngc2403": geometry(load_ngc_radii(inputs["ngc_rings"]), ngc["gas_taper_end_kpc"],
                            ngc["stellar_scaleheight_kpc"], ngc["gas_scaleheight_kpc"], box_kpc),
        "ddo154": ddo_result,
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
