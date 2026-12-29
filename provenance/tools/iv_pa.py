"""Can the radial gas response survive errors in the apparent major axis?"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

from iv_recover import spectra, tabulate, read_live_fields, UNIT_V
from iv_spectrum import infer, check, R, ANGLES, BEAMS, PITCH, CHANNEL, XY

OFFSETS = (-5, -2, -1, 0, 1, 2, 5)


def projection_check():
    check()
    x, y = np.meshgrid(XY, XY, indexing="ij")
    w = np.ones_like(x)
    # Inject pure circular motion around a known, rotated major axis.
    # In addition, divide a solid-rotation velocity field by the assumed
    # in-plane radius so the two coefficients are constant across each
    # finite annulus. This checks the sign of leakage under an axis error.
    for i in ANGLES:
        c, s = np.cos(np.deg2rad(i)), np.sin(np.deg2rad(i))
        for p in OFFSETS:
            angle = np.arctan2(y, x)-np.deg2rad(p)
            length = np.hypot(x, y)
            radius = length*np.hypot(np.cos(angle), np.sin(angle)/c)
            for u, tangential, radial in (
                (40*s*length*np.cos(angle)/radius, 40., 0.),
                (40*s*x/radius, 40*np.cos(np.deg2rad(p)), -40*c*np.sin(np.deg2rad(p))),
            ):
                for r in infer(w, u, i, p):
                    np.testing.assert_allclose([r["vphi"], r["vr"]], [tangential, radial],
                                               atol=1.e-10, rtol=0.)


def rings(tag, reference, table):
    u = read_live_fields(Path(tag, "output_00001/data_00001.h5"), "hydro")[0]
    rho = u[0]
    assert rho.shape == (128,)*3
    vy, vz = [v*UNIT_V/rho for v in u[2:4]]
    result = {}
    for i in ANGLES:
        cube, lost = spectra(rho, vy, vz, i)
        m0, m1 = cube.sum(axis=2), cube@CHANNEL
        for beam in BEAMS:
            sigma = beam/(PITCH*np.sqrt(8*np.log(2)))
            a, b = [gaussian_filter(x, sigma, mode="constant") for x in (m0, m1)]
            for p in OFFSETS:
                fit = infer(a, b, i, p)
                if p == 0:
                    old = [r for r in reference if r["case"] == tag and
                           int(r["inclination"]) == i and float(r["fwhm_kpc"]) == beam]
                    assert len(old) == len(fit) == len(R)
                    for k in ("radius_kpc", "vr", "vphi", "offset", "pixels"):
                        np.testing.assert_allclose([float(r[k]) for r in old],
                                                   [r[k] for r in fit], atol=1.e-9, rtol=0)
                for ring in fit:
                    table.append(dict(case=tag, inclination=i, beam=beam, pa_deg=p,
                                      lost_fraction=lost, **ring))
                result[i, beam, p] = np.array([r["vr"] for r in fit])
    return result


def main():
    projection_check()
    with open("spectra_rings.csv") as f:
        ref = list(csv.DictReader(f))
    table, summary, truth, fits = [], [], {}, {}
    for tag in ("strong", "weak"):
        fits[tag] = rings(tag, ref, table)
        with open(tag+"/final.csv") as f:
            rows = list(csv.DictReader(f))
        np.testing.assert_allclose([float(r["radius_kpc"]) for r in rows], R)
        truth[tag] = np.array([float(r["mean_vr_kms"]) for r in rows])
    tabulate("rings.csv", table)
    # Fixed outer three rings of the prior D diagnostic. Use one PA per image.
    intrinsic = (truth["strong"]-truth["weak"])[-3:].mean()
    for i in ANGLES:
        for beam in BEAMS:
            for limit in (0, 1, 2, 5):
                ps = [p for p in OFFSETS if abs(p) <= limit]
                strong, weak = [np.array([fits[t][i, beam, p][-3:].mean() for p in ps])
                                for t in ("strong", "weak")]
                shared = strong-weak
                lo, hi = strong.min()-weak.max(), strong.max()-weak.min()
                # False contrast from two fits to the same weak-field image.
                null = np.ptp(weak)
                assert lo <= shared.min() and hi >= shared.max()
                summary.append(dict(inclination=i, beam=beam, max_pa_deg=limit,
                                    truth=intrinsic, exact=shared[len(ps)//2],
                                    shared_min=shared.min(), shared_max=shared.max(),
                                    separate_min=lo, separate_max=hi, null_max=null))
    tabulate("contrast.csv", summary)
    stats = {}
    for limit in (0, 1, 2, 5):
        sample = [r for r in summary if r["max_pa_deg"] == limit]
        assert len(sample) == 9
        stats[limit] = dict(shared_min=min(r["shared_min"] for r in sample),
                            shared_max=max(r["shared_max"] for r in sample),
                            separate_min=min(r["separate_min"] for r in sample),
                            separate_max=max(r["separate_max"] for r in sample),
                            null_max=max(r["null_max"] for r in sample),
                            sign_loss=sum(int(r["separate_min"] <= 0) for r in sample),
                            null_overlap=sum(int(r["separate_min"] <= r["null_max"]) for r in sample))
    Path("summary.json").write_text(json.dumps(dict(intrinsic=intrinsic, offsets=stats),
                                               allow_nan=False, indent=2)+"\n")


if __name__ == "__main__":
    main()
