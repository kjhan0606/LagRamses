"""Propagate trial force errors for the fixed Paper III Milky Way forecast."""
import csv
from math import hypot, isclose, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

POWER = NormalDist().inv_cdf(.95) + NormalDist().inv_cdf(.8)


def q_min(radial_padding, vertical_padding):
    """Order bound for nonnegative kernels with symmetrically padded supports."""
    r_outer = 12.75 - radial_padding
    r_inner = 9.25 + radial_padding
    z_inner = 1.75 + vertical_padding
    z_outer = max(0., .25 - vertical_padding)
    return sqrt((z_inner**2 - z_outer**2) / (r_outer**2 - r_inner**2))


def evaluate(row):
    bp, bq, yp, yq, contrast, target = (float(row[key]) for key in
                                         ("BP", "BQ", "YP", "YQ", "D", "sigmaD_80pct"))
    if not isclose(contrast, yp-yq, abs_tol=1.e-12):
        raise ValueError("Archived excess contrast disagrees with the aperture values")
    total_p, total_q = bp+yp, bq+yq
    critical = max(contrast, 0.) / POWER
    if min(total_p, total_q) <= 0 or not isclose(critical, target, abs_tol=1.e-12):
        raise ValueError("Unexpected total restoring force or archived power threshold")
    result = dict(model=row["model"], contrast=contrast, total_p=total_p, total_q=total_q)
    if contrast <= 0:
        return result
    return dict(result, sigma_target=critical, max_fraction_independent=critical/hypot(total_p,total_q),
                max_fraction_shared=critical/abs(total_p-total_q),
                rho_required_at_fraction_0p20=(
                    total_p**2+total_q**2-(critical/.2)**2)/(2*total_p*total_q))


def main(source, report, apertures):
    assert isclose(q_min(.08/5.76, .08/5.76), .2, abs_tol=1.e-12)
    assert isclose(q_min(.08/1.76, 0.), .2, abs_tol=1.e-12)
    assert isclose(q_min(0., .02), .2, abs_tol=1.e-12)
    with Path(source).open() as data:
        fine = [evaluate(row) for row in csv.DictReader(data) if row["grid"] == "fine"]
    if len(fine) != 13 or len({row["model"] for row in fine}) != 13:
        raise ValueError("Expected all 13 fine-grid baryon models")
    with Path(report).open("x", newline="") as stream:
        fields = ["model", "contrast", "total_p", "total_q", "sigma_target",
                  "max_fraction_independent", "max_fraction_shared", "rho_required_at_fraction_0p20"]
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(fine)
    with Path(apertures).open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("radial_padding_kpc", "vertical_padding_kpc", "min_halo_axis_ratio"))
        for dr,dz in ((0.,0.),(.08/5.76,.08/5.76),(.02,.02),(.05,.05),(.10,.10),(0.,.25)):
            writer.writerow((dr,dz,q_min(dr,dz)))


if __name__ == "__main__":
    main(*sys.argv[1:])
