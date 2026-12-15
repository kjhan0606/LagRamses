"""Count particles only. Unresolved zoom centres cannot support a shape fit."""
import csv
import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np


def census(summary, snapshot):
    info = json.loads(summary.read_text())
    assert info["snapshot"] == str(snapshot)
    target = info["selected_candidate"]
    centre = np.array([target[f"center_{axis}_box"] for axis in "xyz"])
    fine = info["particle_mass_levels"]["fine_code_mass"]
    with h5py.File(snapshot, "r") as f:
        header = f["header"].attrs
        def value(name):
            return np.asarray(header[name]).item()
        assert abs(value("aexp") - 1) < 1e-7 and value("boxlen") == 1
        box = value("boxlen_ini") * 1e5 / value("h0")
        level = value("nlevelmax")
        assert level == 9 and 37000 < box < 37200
        particles = f["particles"]
        assert len(particles["mass"]) == info["particle_count"]
        radii = []
        for start in range(0, info["particle_count"], 500000):
            chunk = slice(start, start + 500000)
            xyz = np.column_stack([particles[f"x_{i}"][chunk] for i in (1, 2, 3)])
            delta = xyz.astype(float) - centre
            r = np.linalg.norm(delta - np.rint(delta), axis=1) * box
            assert np.isfinite(r).all()
            inside = r <= 1000 * target["r200c_mpc"]
            assert np.all(particles["mass"][chunk][inside] == fine)
            radii.append(r[inside])
    r = np.concatenate(radii)
    assert len(r) == target["fine_particles_inside_r200c"]
    return r, box, level


def planning():
    # Verify angular normalization and sign for rho proportional to
    # 1 + Re[c (ux+i uy)^2]. Independent isotropic directions are a reference only.
    mu, weight = np.polynomial.legendre.leggauss(8)
    z = (1 - mu[:, None]**2) * np.exp(4j * np.pi * np.arange(32) / 32)
    w = 3.75 * z.conj()
    def mean(y):
        return weight @ y.mean(axis=1) / 2
    c = -.21 + .16j
    np.testing.assert_allclose(mean(w * (1 + (c*z).real)), c, atol=1e-12)
    np.testing.assert_allclose(mean(abs(w)**2), 7.5, atol=1e-12)
    return math.ceil(7.5 / (.26 / 3)**2)


def main(base, dest):
    needed = planning()
    dest.mkdir()
    edges = np.array([64, 101, 138, 174, 210]) * 3500 * np.pi / 648000
    with (dest / "budget.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("group n200 dx_min_kpc zone lo_kpc hi_kpc n null_rms n_goal level_4_cells level_8_cells".split())
        for group, analysis, run in [(205, "shifted_1272778", 1272151), (218, "1273440", 1272880)]:
            summary = base / f"analysis/lcdm_z0_group{group}_zoom_contamination_{analysis}/summary.json"
            snapshot = base / f"runs/lcdm_z0_group{group}_zoom_{run}/output_00001/data_00001.h5"
            r, box, level = census(summary, snapshot)
            counts = []
            for i, (lo, hi) in enumerate([(edges[0], edges[-1]), *zip(edges, edges[1:])]):
                n = np.count_nonzero((r > lo) & (r <= hi))
                counts.append(n)
                levels = [math.ceil(math.log2(box * cells / (hi-lo))) for cells in (4, 8)]
                writer.writerow([group, len(r), box/2**level, i, lo, hi, n,
                                 math.sqrt(7.5/n) if n else "", needed, *levels])
            assert sum(counts[1:]) == counts[0]


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
