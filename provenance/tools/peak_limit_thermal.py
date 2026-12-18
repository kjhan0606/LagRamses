"""Numerical sensitivity of LCDM gas to conservative face limiting at fixed epoch."""
import json
from pathlib import Path

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

N = 256


def read(label):
    path = Path(label) / "output_00001/data_00001.h5"
    gas = np.full((N, N, N, 5), np.nan)
    with h5py.File(path) as f:
        hdr = f["header"].attrs
        a, om, ob, box, h0, level, boundary, length = (
            float(np.asarray(hdr[key]).item())
            for key in ("aexp", "omega_m", "omega_b", "boxlen_ini", "h0", "levelmin", "nboundary", "boxlen")
        )
        assert (level, boundary, length) == (8, 0, 1)
        np.testing.assert_allclose(a, .02000715729523397, rtol=1e-11, atol=0)
        units = physical_units(path, a, box, h0, om)
        vunit = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        amr, hydro = f["amr/level_8"], f["hydro/level_8"]
        assert amr["son_flag"].size == N**3 and not np.any(amr["son_flag"][:])
        for j in range(1, 6):
            field = hydro[f"uold_{j}"]
            assert field.shape == (N**3,) and field.dtype.itemsize == 8
        for start in range(0, 128**3, 65536):
            stop = start + 65536
            centres = np.column_stack([amr[f"xg_{j}"][start:stop] for j in (1, 2, 3)])
            coords = (2*grid_parent_coordinates(centres, 8)[:, None, :] + CHILD_BITS).reshape(-1, 3)
            gas[tuple(coords.T)] = np.column_stack([hydro[f"uold_{j}"][8*start:8*stop] for j in range(1, 6)])
    assert np.isfinite(gas).all()
    gas = gas.reshape(-1, 5)
    rho = gas[:, 0]
    assert rho.min() > 0
    np.testing.assert_allclose(rho.mean(), ob/om, rtol=3e-6, atol=0)
    gas[:, 1:4] /= rho[:, None]
    gas[:, 4] = gas[:, 4]/rho - .5*np.sum(gas[:, 1:4]**2, axis=1)
    assert gas[:, 4].min() > 0
    gas[:, 1:4] *= vunit
    gas[:, 4] *= (2/3)*vunit**2*1e6*1.6735575e-27/1.380649e-23
    return gas, [a, om, ob, box, h0, vunit]


def measure(old, new):
    r, t = old[:, 0], old[:, 4]
    s, u = new[:, 0], new[:, 4]
    frac = abs(u/t - 1)
    return dict(cells=len(t), mean_density_ratio=s.mean()/r.mean(),
                rms_relative_density_change=np.sqrt(np.mean((s/r-1)**2)),
                rms_speed_difference_kms=np.sqrt(np.mean(np.sum((new[:, 1:4]-old[:, 1:4])**2, axis=1))),
                mass_weighted_T_over_mu_K=[np.average(t, weights=r), np.average(u, weights=s)],
                abs_change_K_p50_p99_max=np.percentile(abs(u-t), [50, 99, 100]).tolist(),
                ratio_p01_p50_p99=np.percentile(u/t, [1, 50, 99]).tolist(),
                cells_over_10pct=int(np.count_nonzero(frac > .1)),
                reference_mass_fraction_over_10pct=r[frac > .1].sum()/r.sum())


def main():
    reference, meta = read("reference")
    candidate, other = read("candidate")
    np.testing.assert_allclose(meta, other, rtol=1e-12, atol=0)
    report = dict(a=meta[0], reference=1780046, candidate=1780374,
                  scope="Endpoint sensitivity only. The reference failed pre-cooling positivity.",
                  all_cells=measure(reference, candidate))
    cut = np.percentile(reference[:, 0], 99)
    dense = reference[:, 0] >= cut
    report["upper_density_percentile"] = measure(reference[dense], candidate[dense])
    case = json.loads(Path("candidate/selection.json").read_text())["cases"][0]
    sites = np.asarray(case["sites"])
    assert case["seed"] == 0 and sites.shape == (54, 3) and len(np.unique(sites, axis=0)) == 54
    ids = np.ravel_multi_index(sites.T, (N, N, N))
    report["preselected_sites"] = measure(reference[ids], candidate[ids])
    report["sites"] = sites.tolist()
    report["reference_T_over_mu_K"] = reference[ids, 4].tolist()
    report["candidate_T_over_mu_K"] = candidate[ids, 4].tolist()
    mask = abs(candidate[ids, 4]/reference[ids, 4]-1) > .1
    assert mask.sum() == 1
    report["sensitive_site"] = sites[mask][0].tolist()
    if Path("fine").exists():
        fine, fine_meta = read("fine")
        np.testing.assert_allclose(meta, fine_meta, rtol=1e-12, atol=0)
        report["fine_T_over_mu_K"] = fine[ids, 4].tolist()
        report["half_step_vs_candidate"] = {
            "job": 1780511, "all": measure(candidate, fine),
            "preselected_sites": measure(candidate[ids], fine[ids]),
            "sensitive_site": measure(candidate[ids[mask]], fine[ids[mask]]),
        }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
