"""Measure generated force harmonics from opposite-amplitude FDM mode fixtures."""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from fdm_spatial_convergence import coefficients
from check_fdm_clock import audit


def quadratic_modes(vectors):
    modes = set()
    for i, j in combinations_with_replacement(vectors.tolist(), 2):
        lhs, rhs = np.array(i), np.array(j)
        for mode in (lhs + rhs, lhs - rhs):
            if np.any(mode):
                if mode[np.flatnonzero(mode)[0]] < 0:
                    mode = -mode
                modes.add(tuple(mode))
    if modes.intersection(map(tuple, vectors)):
        raise ValueError("The quadratic modes overlap the seed modes")
    return np.array(sorted(modes), dtype=int)


def paired_modes(root, n, vectors, nseed, endpoint, *, split_sources=False):
    initial_epoch = float(np.float32(0.01))
    initial, final, steps = [], [], []
    for sign in ("positive", "negative"):
        run = root / f"{sign}_{n}"
        n0, step0, f0, _, mass0 = coefficients(
            run / "output_00001/data_00001.h5", vectors, initial_epoch, split_sources=split_sources)
        n1, step1, f1, _, mass1 = coefficients(
            run / "output_00002/data_00002.h5", vectors, endpoint, split_sources=split_sources)
        if n0 != n or n1 != n or step0 != 0 or step1 <= 0:
            raise ValueError("Unexpected FDM mesh or step range")
        np.testing.assert_allclose(mass1, mass0, rtol=1e-9, atol=0)
        level = n.bit_length() - 1
        clock = audit((run / "run.log").read_text().splitlines(), level, step1)
        if not clock["matched"] or clock["levels"][level]["representation"] != "wave":
            raise ValueError("Wave and gas did not evolve on a shared clock")
        initial.append(f0)
        final.append(f1)
        steps.append(step1)
    if steps[0] != steps[1]:
        raise ValueError("Amplitude sign changed the number of gas and wave steps")
    even_initial = 0.5 * (initial[0] + initial[1])[..., nseed:, :]
    even_final = 0.5 * (final[0] + final[1])[..., nseed:, :]
    odd_seed = 0.5 * (final[0] - final[1])[..., :nseed, :]
    return steps[0], even_initial, even_final, odd_seed


def measure(root, parent, endpoint):
    seed = np.asarray(json.loads((parent / "signed_modes.json").read_text())["vectors"], dtype=int)
    harmonics = quadratic_modes(seed)
    vectors = np.vstack((seed, harmonics))
    report = {"endpoint": endpoint, "seed_modes": seed.tolist(), "quadratic_modes": harmonics.tolist(), "grids": {}}
    changes = {}
    for n in (64, 128):
        if np.max(abs(vectors)) >= n / 2:
            raise ValueError("Aliased quadratic Fourier mode")
        steps, even_initial, even_final, odd_seed = paired_modes(root, n, vectors, len(seed), endpoint)
        changes[n] = even_final - even_initial
        seed_norm = np.linalg.norm(odd_seed)
        if seed_norm <= 0 or not np.isfinite(seed_norm):
            raise ValueError("Invalid seed force amplitude")
        report["grids"][n] = {
            "steps": steps,
            "seed_force_norm": float(seed_norm),
            "even_initial_to_final_odd_seed_norm": float(np.linalg.norm(even_initial) / seed_norm),
            "even_final_to_odd_seed_norm": float(np.linalg.norm(even_final) / seed_norm),
            "even_change_to_odd_seed_norm": float(np.linalg.norm(changes[n]) / seed_norm),
            "dominant_generated_mode": harmonics[np.argmax(np.linalg.norm(changes[n], axis=1))].tolist(),
        }
    fine_norm = np.linalg.norm(changes[128])
    if fine_norm <= 0 or not np.isfinite(fine_norm):
        raise ValueError("No finite generated harmonic signal")
    report["change_64_to_128_relative_to_fine_harmonic_growth"] = float(
        np.linalg.norm(changes[128] - changes[64]) / fine_norm
    )
    return report


def source_report(root, parent, endpoint):
    seed = np.array(json.loads((parent / "signed_modes.json").read_text())["vectors"], dtype=int)
    modes = quadratic_modes(seed)
    vectors = np.vstack((seed, modes))
    changes = {}
    grids = {}
    sources = ("total", "gas", "wave")
    for n in (64, 128):
        if np.max(abs(vectors)) >= n / 2:
            raise ValueError("Aliased quadratic Fourier mode")
        steps, initial, final, _ = paired_modes(root, n, vectors, len(seed), endpoint, split_sources=True)
        total, gas, wave = final - initial
        for source, value in zip(sources, (total, gas, wave), strict=True):
            changes[n, source] = value
        norm = np.linalg.norm(total)
        if not np.isfinite(norm) or norm <= 0:
            raise ValueError("No finite generated force")
        closure = np.linalg.norm(total - gas - wave) / norm
        if closure > 1.e-6:
            raise ValueError("Gas and wave contributions do not close on the generated force")
        grids[n] = dict(
            steps=steps,
            gas_norm_over_total=float(np.linalg.norm(gas) / norm),
            wave_norm_over_total=float(np.linalg.norm(wave) / norm),
            cross_power_over_total=float(2*np.vdot(gas, wave).real / norm**2),
            closure_over_total=float(closure),
        )
    refinement = {}
    for source in sources:
        fine = changes[128, source]
        norm = np.linalg.norm(fine)
        refinement[source] = float(np.linalg.norm(fine - changes[64, source]) / norm) if norm else None
    return dict(endpoint=endpoint, quadratic_modes=modes.tolist(), grids=grids,
                change_64_to_128_over_fine_by_source=refinement)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "parent"):
        parser.add_argument(name, type=Path)
    parser.add_argument("endpoint", type=float)
    parser.add_argument("--split-sources", action="store_true")
    args = parser.parse_args()
    analysis = source_report if args.split_sources else measure
    print(json.dumps(analysis(args.root, args.parent, args.endpoint), indent=2, allow_nan=False))
