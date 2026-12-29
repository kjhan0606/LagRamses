"""Test the rotation criterion after measuring the original gas contrasts."""
import csv

import numpy as np

from native import frame, SI


def write_csv(name, rows):
    with open(name, "x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def measure(host, rows):
    with np.load(host+".npz", allow_pickle=False) as f:
        gas = f["gas"]
    axis = frame(gas, 10.)
    pos, vel = gas[:, :3], gas[:, 4:7]
    z = pos @ axis
    rx = pos - z[:, None]*axis
    r = np.linalg.norm(rx, axis=1)
    weight = gas[:, 3]*gas[:, 7]
    result = []
    np.testing.assert_array_equal([float(row["r_kpc"]) for row in rows], np.arange(7.25,14.,.5))
    for row in rows:
        c = float(row["r_kpc"])
        mask = (r >= c-.25) & (r < c+.25) & (abs(z) < 1.) & (weight > 0.)
        w = weight[mask]
        assert len(w) > 0
        neff = w.sum()**2/(w@w)
        radial = rx[mask]/r[mask, None]
        vr = np.sum(radial*vel[mask], axis=1)
        phi = np.sum(np.cross(axis, radial)*vel[mask], axis=1)
        v = np.average(phi, weights=w)
        rms = np.sqrt(np.average(vr**2, weights=w))
        sigma = np.sqrt(np.average((phi-v)**2, weights=w))
        assert np.isfinite([v, rms, sigma, neff]).all()
        usable = neff >= 100 and v > 0
        np.testing.assert_allclose([neff,v,SI*v**2/c if usable else np.nan],
                                   [float(row[k]) for k in ("neff","vphi_kms","stream")],
                                   rtol=1.e-9, atol=0., equal_nan=True)
        result.append(dict(host=host, r_kpc=c, neff=neff, vphi_kms=v,
                           mean_vr_kms=np.average(vr, weights=w),
                           rms_vr_kms=rms, sigma_phi_kms=sigma,
                           measurable=int(usable), radial_ge_rotation=int(rms >= abs(v)),
                           dispersion_ge_rotation=int(sigma >= abs(v)),
                           passes=int(usable and v > max(rms,sigma))))
    return result


if __name__ == "__main__":
    with open("256/rings.csv") as f:
        rows = [row for row in csv.DictReader(f)
                if row["statistic"] == "median" and row["axis"] == "zero"]
    hosts = sorted(set(t["host"] for t in rows))
    assert len(hosts) == 8
    rings, summary = [], []
    for h in hosts:
        local = measure(h, [t for t in rows if t["host"] == h])
        rings.extend(local)
        def count(key):
            return sum(t[key] for t in local)
        summary.append(dict(host=h, measurable=count("measurable"),
                            radial_ge_rotation=count("radial_ge_rotation"),
                            dispersion_ge_rotation=count("dispersion_ge_rotation"),
                            passes=count("passes"),
                            outer_passes=sum(t["passes"] for t in local[6:]),
                            min_vphi_kms=min(t["vphi_kms"] for t in local),
                            max_rms_vr_kms=max(t["rms_vr_kms"] for t in local),
                            max_sigma_phi_kms=max(t["sigma_phi_kms"] for t in local)))
    write_csv("kinematics.csv", rings)
    write_csv("support.csv", summary)
