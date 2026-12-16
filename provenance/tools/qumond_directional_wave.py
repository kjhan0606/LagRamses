"""Weak baryon waves in a prescribed uniform Newtonian external field."""
import argparse
import json
from pathlib import Path

import numpy as np

from paired_parent_ic import store

OMEGA = 0.0493017
EXTERNAL = 6e-9
CASES = {
    "parallel": (EXTERNAL, 0., 0.),
    "oblique": (EXTERNAL / np.sqrt(2), EXTERNAL / np.sqrt(2), 0.),
    "transverse": (0., EXTERNAL, 0.),
}
LEVELS = (5, 6)


def prepare(root, template, amplitude):
    for level in LEVELS:
        n = 2**level
        ic = root / f"ic{level}"
        ic.mkdir()
        phi = 2 * np.pi * (np.arange(n) + .5) / n
        # GRAFIC stores successive z planes with x contiguous within a row.
        store(ic / "ic_deltab", np.broadcast_to(amplitude * np.cos(phi), (n, n, n)), OMEGA)
        zero = np.zeros((n, n, n))
        for axis in "xyz":
            store(ic / f"ic_velb{axis}", zero, OMEGA)
        for name, external in CASES.items():
            case = root / f"{level}_{name}"
            case.mkdir()
            nml = template.read_text().format(level=level, cap=level + 1, ngrid=n**3, vector=",".join(map(str, external)))
            (case / "effective.nml").write_text(nml)


def audit_case(case, level, name):
    files = sorted(case.glob("composite_epoch_00000_rank*_leaf.tsv"))
    if len(files) != 2:
        raise ValueError(f"Expected an initial publication from both ranks in {case}")
    constants = []
    for file in files:
        with file.open() as stream:
            line = stream.readline().split()
            if line[:2] != ["#", "constants"]:
                raise ValueError("Cannot read published QUMOND normalization")
            constants.append(np.array(line[2:], dtype=float))
    np.testing.assert_array_equal(*constants)
    _, a0, *external = constants[0]
    external = np.array(external)
    y = np.linalg.norm(external) / a0
    projection = external[0] / np.linalg.norm(external)
    nu = (1 + np.sqrt(1 + 4 / y)) / 2
    slope = -(nu - 1) / (2 * nu - 1)
    expected = nu * (1 + slope * projection**2)
    points = np.concatenate([np.loadtxt(file, usecols=(1, 2, 3, 4, 5, 6, 7, 8)) for file in files])
    n = 2**level
    cells = np.floor(points[:, 1:4] * n).astype(int)
    if len(points) != n**3 or len(np.unique(cells, axis=0)) != n**3 or (points[:, 0] != level).any():
        raise ValueError("Published geometry differs from the uniform initial cube")
    np.testing.assert_allclose(points[:, 4], 1 / n)
    rho = points[:, 5] - points[:, 5].mean()
    modes = np.exp(-2j * np.pi * points[:, 1:4])
    density_coeff = rho @ modes
    if np.max(abs(density_coeff[1:])) > 1e-8 * abs(density_coeff[0]):
        raise ValueError("Wrong GRAFIC orientation")
    phin, phiq = points[:, 6:8].T @ modes[:, 0] / len(points)
    perturbation_ratio = float(4 * np.pi * abs(phin) / np.linalg.norm(external))
    actual = phiq / phin
    if not 0 < perturbation_ratio < .02:
        raise ValueError(f"Wave is outside the weak forcing regime in {case}")
    return dict(level=level, geometry=name, external_over_a0=float(y),
                max_newtonian_wave_over_external=perturbation_ratio,
                cosine_squared=float(projection**2), expected_gain=float(expected),
                measured_gain=float(actual.real), phase_quadrature=float(actual.imag),
                relative_gain_error=float(abs(actual.real / expected - 1)))


def analyze(root):
    rows = [audit_case(root / f"{level}_{name}", level, name) for level in LEVELS for name in CASES]
    with (root / "waves.json").open("x") as output:
        json.dump(rows, output, indent=2, allow_nan=False)
        output.write("\n")
    for name in CASES:
        coarse, fine = [row for row in rows if row["geometry"] == name]
        if not (fine["relative_gain_error"] < .01 and
                fine["relative_gain_error"] <= coarse["relative_gain_error"] + 5e-5
                and abs(fine["phase_quadrature"]) < .001):
            raise ValueError(f"Resolved force gain differs from the linear response for {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "analyze"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--template", type=Path)
    parser.add_argument("--amplitude", type=float, default=1e-4, choices=(1e-4, 1e-3))
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.root, args.template, args.amplitude)
    else:
        analyze(args.root)
