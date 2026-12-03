"""Stage and verify a common-A_s paired replay of the archived GR-based GRAFIC ICs."""

import argparse
from contextlib import ExitStack
import json
import math
from pathlib import Path

import numpy as np

from lcdm_g434_music_replay import open_field, read_plane


BRANCHES = {"qumond": "qumond_baryon_only_gr", "lcdm": "lcdm"}
FIELDS = ("ic_deltab",) + tuple(
    f"ic_{kind}{axis}" for kind in ("velb", "velc", "posc") for axis in "xyz"
)


def prepare(archive, output, normalization):
    pnorm = normalization["reference"]["force_pnorm"]
    for branch, norm_key in BRANCHES.items():
        source = (archive / f"{branch}_n256.conf").read_text()
        lines = source.splitlines()
        for required in ("boxlength = 25", "zstart = 49", "baryons = yes", "use_2LPT = no",
                         "use_LLA = no", "levelmin = 8", "levelmax = 8", "seed[8] = 20261103"):
            if lines.count(required) != 1:
                raise ValueError(f"Unexpected archived MUSIC setup for {branch}: {required}")
        scale = normalization[norm_key]["vfact_scale"]
        updates = {
            "[setup]": f"[setup]\nforce_pnorm = {pnorm:.17g}\nvfact_scale = {scale:.17g}",
            "[random]": "[random]\nrestart = yes",
            f"filename = {archive / ('ics_' + branch)}": f"filename = {output / ('ics_' + branch)}",
        }
        for old, new in updates.items():
            if lines.count(old) != 1:
                raise ValueError(f"Cannot stage archived config line: {old}")
            lines[lines.index(old)] = new
        with (output / f"{branch}.conf").open("x") as stream:
            stream.write("\n".join(lines) + "\n")


def compare_field(old, new, factor):
    old_power = new_power = error_power = 0.
    min_density = np.inf
    is_density = old.name == "ic_deltab"
    with ExitStack() as stack:
        ref, old_header, (nx, ny, nz) = open_field(stack, old)
        trial, new_header, _ = open_field(stack, new)
        if old_header != new_header:
            raise ValueError(f"Changed GRAFIC header in {new}")
        for _ in range(nz):
            original = read_plane(ref, nx * ny, old).astype(float)
            measured = read_plane(trial, nx * ny, new).astype(float)
            difference = measured - factor * original
            old_power += float(np.dot(original, original))
            new_power += float(np.dot(measured, measured))
            error_power += float(np.dot(difference, difference))
            if is_density:
                min_density = min(min_density, 1. + measured.min())
    if old_power <= 0:
        raise ValueError(f"Zero archived field norm in {old}")
    relative_l2 = math.sqrt(error_power / old_power) / factor
    if relative_l2 > 5e-5 or min_density <= 0:
        raise ValueError(f"Incorrect signed rescaling or nonpositive density in {new}")
    return dict(expected_amplitude_ratio=factor, measured_rms_ratio=math.sqrt(new_power / old_power),
                relative_l2_from_scaled_archive=relative_l2,
                min_one_plus_delta=float(min_density) if is_density else None)


def check(archive, output, normalization):
    report = {}
    target = normalization["reference"]["force_pnorm"]
    for branch, norm_key in BRANCHES.items():
        norm = normalization[norm_key]
        displacement_scale = math.sqrt(target / norm["music_pnorm"])
        velocity_scale = displacement_scale * norm["vfact_scale"]
        folder = Path("ics_" + branch) / "level_008"
        report[branch] = {
            name: compare_field(archive / folder / name, output / folder / name,
                                velocity_scale if name.startswith("ic_vel") else displacement_scale)
            for name in FIELDS
        }
    with (output / "field_rescaling.json").open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "check"))
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("normalization_json", type=Path)
    args = parser.parse_args()
    task = prepare if args.action == "stage" else check
    task(args.archive, args.output, json.loads(args.normalization_json.read_text()))
