"""Resolve the gravity and thermal-pressure sources of parent-grid gas compression."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

from g434_matched_density_sites import high_density
from g434_matched_inflow import SECONDS_PER_MYR, divergence
from g434_matched_thermal import N, refmap
from g434_matched_velocity import snapshot_gas_moments
from ramses_snapshot_units import M_PER_KPC


def measure(snapshot, mask, epoch):
    moments, header = snapshot_gas_moments(snapshot, include_forces=True)
    np.testing.assert_allclose(header["aexp"], epoch, rtol=1.e-10, atol=0)
    cell_km = header["physical_box_kpc"] * M_PER_KPC/(1000*N)
    settings = []
    for sigma in (0, 1, 2):
        averaged = np.array([gaussian_filter(field, sigma, mode="wrap") for field in moments]) if sigma else moments
        density = averaged[0]
        wind = averaged[1:4]/density
        pressure = averaged[4]
        gradient = np.stack([np.roll(pressure, -1, axis=i)-np.roll(pressure, 1, axis=i) for i in range(3)])
        thermal_acceleration = -gradient/(2*cell_km*density)
        gravity_acceleration = averaged[5:8]/density
        gravity = -divergence(gravity_acceleration, cell_km)*SECONDS_PER_MYR
        thermal = -divergence(thermal_acceleration, cell_km)*SECONDS_PER_MYR
        compression = -divergence(wind, cell_km)
        peak = high_density(density[mask], .01)
        regions = {}
        for name, selected in (("shared_zoom", np.ones(mask.sum(), dtype=bool)), ("dense_1pct", peak)):
            w = density[mask][selected]
            g, p, c = (field[mask][selected] for field in (gravity, thermal, compression))
            avg = lambda x: float(np.average(x, weights=w))
            g2, p2, cross = avg(g*g), avg(p*p), avg(g*p)
            regions[name] = dict(cells=int(selected.sum()), gravity_mean_myr2_inverse=avg(g),
                pressure_mean_myr2_inverse=avg(p), combined_mean_myr2_inverse=avg(g+p),
                gravity_rms_myr2_inverse=np.sqrt(g2), pressure_rms_myr2_inverse=np.sqrt(p2),
                combined_rms_myr2_inverse=np.sqrt(avg((g+p)**2)),
                pressure_projection_onto_gravity=cross/g2,
                gravity_pressure_cosine=cross/np.sqrt(g2*p2),
                compression_mean_myr_inverse=avg(c),
                compression_mass_fraction_positive=avg(c>0))
        settings.append(dict(gaussian_sigma_cells=sigma, regions=regions))
    return dict(header=header, cell_physical_kpc=header["physical_box_kpc"]/N, settings=settings)


def compare(lcdm_mask, qumond_mask, lcdm, qumond, newton, epoch):
    left, left_registration = refmap(lcdm_mask)
    right, right_registration = refmap(qumond_mask)
    np.testing.assert_array_equal(left, right)
    np.testing.assert_array_equal(left_registration, right_registration)
    mask = left.astype(bool)
    result = {label: measure(snapshot, mask, epoch)
              for label, snapshot in (("lcdm", lcdm), ("qumond", qumond), ("newton", newton))}
    for key in ("h0", "box_mpc_h", "physical_box_kpc"):
        np.testing.assert_allclose([r["header"][key] for r in result.values()], result["qumond"]["header"][key],
                                   rtol=1.e-10, atol=0)
    for key in ("omega_m", "omega_b"):
        np.testing.assert_allclose(result["newton"]["header"][key], result["qumond"]["header"][key], rtol=1.e-10)
    return dict(aexp=epoch, grid=N, models=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm_mask", "qumond_mask", "lcdm", "qumond", "newton"):
        parser.add_argument(name, type=Path)
    parser.add_argument("epoch", type=float)
    args = parser.parse_args()
    print(json.dumps(compare(**vars(args)), indent=2, allow_nan=False))
