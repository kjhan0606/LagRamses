"""Measure registered z=99 fields in parent cells traced from a selected halo."""
import json
from pathlib import Path
import sys

import numpy as np

from lcdm_g434_trace_density import grid, traced


def moments(x, y):
    """Equal-volume means and centered (xx, yy, xy) moments for one component."""
    means = np.array([x.mean(), y.mean()])
    xc = x - means[0]
    yc = y - means[1]

    def products(a, b):
        return np.array([(a*a).mean(), (b*b).mean(), (a*b).mean()])

    total = products(xc, yc)
    xp = xc.mean(axis=1, keepdims=True)
    yp = yc.mean(axis=1, keepdims=True)
    within = products(xc-xp, yc-yp)
    np.testing.assert_allclose(total, within + products(xp, yp),
                               rtol=1.e-10, atol=max(total[:2])*1.e-12)
    return means, np.stack([total, within])


def summarize(components):
    means = np.stack([component[0] for component in components])
    result = dict(mean_left=means[:, 0].tolist(), mean_right=means[:, 1].tolist())
    for name, (xx, yy, xy) in zip(("about_trace_mean", "about_parent_cell_means"),
                                  sum(component[1] for component in components)):
        result[name] = dict(rms_left=np.sqrt(xx), rms_right=np.sqrt(yy),
                            right_over_left=np.sqrt(yy/xx) if xx > 0 else None,
                            correlation=xy/np.sqrt(xx*yy) if xx*yy > 0 else None,
                            difference_rms=np.sqrt(max(0., xx+yy-2*xy)))
    return result


def measure(seed, target, mode, *, levels=(8, 12)):
    """Sample the requested GRAFIC levels in the same translated parent cells."""
    if not levels or tuple(sorted(set(levels))) != tuple(levels) or min(levels) < 8:
        raise ValueError("Expected increasing initial levels starting at or above 8")
    points = np.loadtxt(seed/"points.txt")
    parents = np.floor(256*points).astype(int)
    np.testing.assert_allclose(256*points, parents+.5, rtol=0, atol=1.e-8)
    shift = json.loads((seed/"regions.json").read_text())[target]["shift"]
    cells = (parents + shift) % 256
    branches = ("l", "q") if mode == "models" else ("l",)
    for branch in branches:
        summary = json.loads((seed/f"{branch}.json").read_text())
        finest, = (row for row in summary if row["level"] == levels[-1])
        if finest["fully_refined_trace_cells"] != len(cells):
            raise ValueError("Incomplete trace at the requested finest level")
    report = dict(seed=str(seed), target=target, mode=mode, z=99, shift_xyz=shift,
                  weighting="equal volume within the traced parent cells",
                  left="LCDM baryons", right="QUMOND baryons" if mode=="models" else "LCDM CDM")
    for level in levels:
        grids = {}
        for branch in branches:
            directory = seed/branch/f"ics/level_{level:03d}"
            omega = .315 if branch == "l" else .0493017
            mask, origin = grid(directory/"ic_refmap", 99, level, omega_m=omega)
            grids[branch] = directory, omega, mask, origin
        if mode == "models":
            np.testing.assert_array_equal(grids["l"][3], grids["q"][3])
            assert grids["l"][2].shape == grids["q"][2].shape

        width = 2**(level-8)

        def sample(branch, field):
            directory, omega, mask, origin = grids[branch]
            data, offset = grid(directory/field, 99, level, omega_m=omega)
            np.testing.assert_array_equal(origin, offset)
            return traced(mask, data, origin, cells, width)

        row = dict(cells=len(cells)*width**3)
        if mode == "models":
            row["density_contrast"] = summarize([moments(sample("l", "ic_deltab"),
                                                         sample("q", "ic_deltab"))])
        right, species = ("q", "b") if mode == "models" else ("l", "c")
        components = []
        speed_squared = np.zeros((len(cells), width**3)) if mode == "species" else None
        for axis in "xyz":
            baryons = sample("l", "ic_velb"+axis)
            partner = sample(right, "ic_vel"+species+axis)
            components.append(moments(baryons, partner))
            if speed_squared is not None:
                speed_squared += (baryons - partner)**2
            del baryons, partner
        velocities = summarize(components)
        row["peculiar_velocity_kms"] = velocities
        if speed_squared is not None:
            # The regional baryon-CDM drift disappears if each species is centred first.
            bulk = np.array(velocities["mean_left"]) - velocities["mean_right"]
            centred = velocities["about_trace_mean"]["difference_rms"]
            mean_square = float(speed_squared.mean())
            np.testing.assert_allclose(mean_square, bulk @ bulk + centred**2, rtol=1.e-10, atol=1.e-13)
            quantiles = np.quantile(np.sqrt(speed_squared), [.1, .5, .9])
            row["baryon_minus_cdm"] = dict(
                mean_vector_kms=bulk.tolist(), bulk_speed_kms=float(np.linalg.norm(bulk)),
                rms_speed_kms=np.sqrt(mean_square), rms_about_bulk_kms=centred,
                bulk_fraction_of_mean_square=float(bulk @ bulk / mean_square) if mean_square else None,
                speed_p10_p50_p90_kms=quantiles.tolist())
        report[f"level_{level}"] = row
    return report


if __name__ == "__main__":
    seed, target, mode = sys.argv[1:]
    assert mode in ("models", "species")
    print(json.dumps(measure(Path(seed), target, mode), indent=2, allow_nan=False))

