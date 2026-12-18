"""Compare archived AMR forces after volume averaging onto the base grid."""
import json
from pathlib import Path

import h5py
import numpy as np


def moments(index, weight, force, cells):
    volumes = np.bincount(index, weights=weight, minlength=cells)
    assert np.allclose(volumes, 1.0 / cells, rtol=0, atol=2e-15)
    mean = np.column_stack([
        np.bincount(index, weights=weight * force[:, i], minlength=cells) / volumes
        for i in range(3)
    ])
    total = np.sum(weight[:, None] * force**2)
    coarse = np.sum(volumes[:, None] * mean**2)
    subcell = np.sum(weight[:, None] * (force - mean[index])**2)
    np.testing.assert_allclose(total, coarse + subcell, rtol=1e-12, atol=1e-30)
    return mean, float(total), float(coarse), float(subcell)


def read(path):
    indices, weights, forces = [], [], []
    with h5py.File(path, "r") as f:
        header = f["header"].attrs
        levelmin = int(header["levelmin"][0])
        aexp = float(header["aexp"][0])
        omega = float(header["omega_m"][0])
        epot = float(header["epot_tot_old"][0])
        assert levelmin == 3
        side = 2**levelmin
        for name in f["amr"]:
            lev = int(name.split("_")[1])
            if lev < levelmin:
                continue
            grid = f["amr"][name]
            coord = np.column_stack([grid[f"xg_{i}"][:] for i in (1, 2, 3)])
            origin = coord * 2**(lev - 1) - .5
            np.testing.assert_allclose(origin, np.rint(origin), atol=1e-7, rtol=0)
            octants = (np.arange(8)[:, None] >> np.arange(3)) & 1
            xyz = (2 * np.rint(origin).astype(int)[:, None, :] + octants).reshape(-1, 3) % 2**lev
            leaf = grid["son_flag"][:] == 0
            force = np.column_stack([f["gravity"][name][f"f_{i}"][:] for i in (1, 2, 3)])
            assert len(force) == len(xyz) == len(leaf)
            assert np.isfinite(force[leaf]).all()
            parent = xyz[leaf] // 2**(lev - levelmin)
            index = np.ravel_multi_index(parent.T, (side, side, side))
            indices.append(index)
            weights.append(np.full(np.count_nonzero(leaf), 2.0**(-3 * lev)))
            forces.append(force[leaf])
    index, weight, force = map(np.concatenate, (indices, weights, forces))
    mean, total, coarse, subcell = moments(index, weight, force, side**3)
    # This is the estimator used in force_fine for ordinary LCDM with
    # all dark-energy and neutrino modifiers disabled.
    estimator = -total / (2 * 1.5 * omega * aexp)
    return mean, dict(aexp=aexp, leaf_count=len(weight), volume=float(weight.sum()),
                      force_squared=total, coarse_force_squared=coarse,
                      subcell_force_squared=subcell, force_estimator=estimator,
                      saved_epot_old=epot,
                      estimator_difference_over_saved=(estimator-epot)/abs(epot))


def main():
    # One coarse cell with equal and opposite subcell forces has zero mean.
    mean, total, coarse, sub = moments(np.array([0, 0]), np.array([.5, .5]),
                                       np.array([[1., 0, 0], [-1., 0, 0]]), 1)
    assert np.array_equal(mean, np.zeros((1, 3))) and total == sub == 1 and coarse == 0
    off, off_report = read(Path("src/off/output_00001/data_00001.h5"))
    on, on_report = read(Path("src/on/output_00001/data_00001.h5"))
    assert abs(off_report["aexp"] - on_report["aexp"]) < 1e-12
    norm = float(np.linalg.norm(off))
    assert norm > 0
    difference = on - off
    # Lowest Fourier modes of the common base grid use the same coordinates.
    delta_k = np.fft.fftn(difference.reshape(8, 8, 8, 3), axes=(0, 1, 2))
    off_k = np.fft.fftn(off.reshape(8, 8, 8, 3), axes=(0, 1, 2))
    modes = np.fft.fftfreq(8) * 8
    k2 = sum(x*x for x in np.meshgrid(modes, modes, modes, indexing="ij"))
    bands = {}
    for name, selection in (("1_to_2", (k2 >= 1) & (k2 < 4)),
                            ("2_to_4", (k2 >= 4) & (k2 < 16))):
        denominator = float(np.linalg.norm(off_k[selection]))
        assert denominator > 0
        bands[name] = float(np.linalg.norm(delta_k[selection]) / denominator)
    print(json.dumps(dict(off=off_report, on=on_report,
                          relative_common_grid_l2=float(np.linalg.norm(difference)/norm),
                          relative_common_grid_linf=float(np.max(np.linalg.norm(difference, axis=1)) /
                                                          np.max(np.linalg.norm(off, axis=1))),
                          relative_fourier_bands=bands,
                          scope="Evolved small fixture at one snapshot. No same-source isolation or convergence claim."),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
