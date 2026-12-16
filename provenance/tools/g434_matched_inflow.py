"""Measure compression and continuity terms on the common periodic Group 434 grid."""

import argparse
import json
from pathlib import Path

import numpy as np

from g434_matched_density_sites import high_density
from g434_matched_thermal import LEVEL, N, refmap
from g434_matched_velocity import snapshot_gas_moments
from ramses_snapshot_units import M_PER_KPC

SECONDS_PER_MYR = 1.e6*365.25*86400.


def divergence(vector, cell_width_km):
    """Use the centered flux on each face, with a periodic boundary."""
    result = np.zeros_like(vector[0])
    for axis, component in enumerate(vector):
        result += np.roll(component, -1, axis=axis)-np.roll(component, 1, axis=axis)
    result *= SECONDS_PER_MYR/(2*cell_width_km)
    flux_scale = np.max(abs(vector))*SECONDS_PER_MYR/cell_width_km
    if abs(result.mean()) > 1.e-12*flux_scale:
        raise ValueError("Periodic divergence fails to close")
    return result


def region_metrics(density, compression, growth, cell_mask):
    weights = density[cell_mask]
    result = dict(cells=int(cell_mask.sum()), relative_density_mean=float(weights.mean()))
    for name, values in (("negative_peculiar_velocity_divergence", compression[cell_mask]),
                         ("eulerian_contrast_growth", growth[cell_mask])):
        result[name] = dict(volume_mean_myr_inverse=float(values.mean()),
                            mass_mean_myr_inverse=float(np.average(values, weights=weights)),
                            mass_fraction_positive=float(weights[values>0].sum()/weights.sum()),
                            rms_myr_inverse=float(np.sqrt(np.mean(values**2))))
    return result


def measure(path, mask, epoch):
    moments, header = snapshot_gas_moments(path)
    np.testing.assert_allclose(header["aexp"], epoch, rtol=1.e-10, atol=0)
    cell = 100000*header["box_mpc_h"]*epoch/(N*header["h0"])
    mean_mass = moments[0].mean()
    density = moments[0]/mean_mass
    # v is peculiar velocity in km/s and the cell length is physical.
    compression = -divergence(moments[1:]/moments[0], cell*M_PER_KPC/1000.)
    growth = -divergence(moments[1:]/mean_mass, cell*M_PER_KPC/1000.)
    ranked = np.zeros_like(mask)
    ranked[mask] = high_density(density[mask], .01)
    return dict(header=header, parent_cell_physical_kpc=cell,
                shared_zoom_region=region_metrics(density, compression, growth, mask),
                highest_density_one_percent=region_metrics(density, compression, growth, ranked))


def compare(lcdm_mask, qumond_mask, lcdm_path, qumond_path, epoch, newton_path=None):
    lhs, lhs_geometry = refmap(lcdm_mask)
    rhs, rhs_geometry = refmap(qumond_mask)
    np.testing.assert_array_equal(lhs, rhs)
    np.testing.assert_array_equal(lhs_geometry, rhs_geometry)
    mask = lhs.astype(bool)
    result = {label: measure(path, mask, epoch) for label,path in
              (("lcdm", lcdm_path), ("qumond", qumond_path))}
    for param in ("h0", "box_mpc_h"):
        np.testing.assert_allclose(result["lcdm"]["header"][param],
                                   result["qumond"]["header"][param], rtol=1.e-10, atol=0)
    if newton_path is not None:
        result["newton"] = measure(newton_path, mask, epoch)
        for param in ("omega_m", "omega_b", "h0", "box_mpc_h"):
            np.testing.assert_allclose(result["newton"]["header"][param],
                                       result["qumond"]["header"][param], rtol=1.e-10, atol=0)
    return dict(grid_level=LEVEL, aexp=epoch,
                scope="Instantaneous parent-grid peculiar flow. Positive compression is converging. "
                      "The continuity estimate uses mass and momentum projected onto the parent grid.",
                models=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm_mask", "qumond_mask", "lcdm_snapshot", "qumond_snapshot"):
        parser.add_argument(name, type=Path)
    parser.add_argument("scale_factor", type=float)
    parser.add_argument("--newton", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.lcdm_mask, args.qumond_mask, args.lcdm_snapshot,
                             args.qumond_snapshot, args.scale_factor, args.newton),
                     indent=2, allow_nan=False))
