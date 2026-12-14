"""Baryon-only feasibility of matched central accelerations in three SPARC pilots."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights
from sparc_baryon_feature_screen import DISK_ML, BULGE_ML

PILOTS = ("NGC2403", "NGC7793", "DDO154")
DIGEST = "0a80cc90714828cc28b7dd57923576714d209f2490328c087c4a4ad607faf588"
GRID = (0., .01, .02, .03, .05, .10)
KPC_M = 3.0856775814913673e19


def read_baryons(archive, galaxy):
    if galaxy not in PILOTS:
        raise ValueError("Only pilot galaxies are admitted")
    with archive.open(galaxy+"_rotmod.dat") as f:
        return np.loadtxt(f, usecols=(0, 3, 4, 5), ndmin=2)


def candidates(table):
    r, gas, disk, bulge = np.asarray(table, float).T
    if (r.ndim != 1 or not r.size or not np.isfinite(table).all()
            or np.any(r <= 0) or np.any(np.diff(r) <= 0)):
        raise ValueError("Invalid radial baryon profile")
    v2 = (gas*abs(gas) + DISK_ML[:, None]*disk*abs(disk) + BULGE_ML*bulge*abs(bulge))
    windows, rows = {}, []
    for stride in STRIDES:
        idx, w = contrast_weights(np.log10(r), stride)
        span = r[idx[:, 2]]-r[idx[:, 0]]
        ok = ((r[idx[:, 0]] >= 1) & (span >= .5) & (span <= 4)
              & (v2[:, idx] >= 100).all(axis=(0, 2)))
        idx, w, span = idx[ok], w[ok], span[ok]
        windows[str(stride)] = len(idx)
        log_g = np.log10(v2[:, idx]*1.e6/(KPC_M*r[idx]))
        bends = (log_g*w).sum(axis=2)
        for i, inner in enumerate(idx):
            for j in np.flatnonzero(idx[:, 0] > inner[2]):
                outer = idx[j]
                offset = log_g[:, j, 1]-log_g[:, i, 1]
                # Ratio of two positive affine functions of one common M/L
                # is monotone or constant. Endpoints bound the whole interval.
                rows.append(dict(stride=stride, inner_kpc=r[inner].tolist(),
                                 outer_kpc=r[outer].tolist(),
                                 span_ratio=float(max(span[i], span[j])/min(span[i], span[j])),
                                 center_log10_gbar_si=[log_g[:, k, 1].tolist() for k in (i, j)],
                                 outer_minus_inner_dex=offset.tolist(),
                                 nominal_dex=float(abs(offset[1])),
                                 robust_dex=float(max(abs(offset[0]), abs(offset[-1]))),
                                 inner_bend_dex=bends[:, i].tolist(), outer_bend_dex=bends[:, j].tolist()))
    return windows, rows


def summarize(rows, metric):
    ordered = sorted(rows, key=lambda p: (p[metric], p["stride"], p["inner_kpc"], p["outer_kpc"]))
    by_end = sorted(ordered, key=lambda p: p["outer_kpc"][-1])
    # Earliest finishing interval gives maximum cardinality under the
    # conservative constraint that entire pair spans must be disjoint.
    curve = []
    for tolerance in GRID:
        last, packed, count = -np.inf, 0, 0
        for p in by_end:
            if p[metric] > tolerance + 1.e-14:
                continue
            count += 1
            if p["inner_kpc"][0] > last:
                last = p["outer_kpc"][-1]
                packed += 1
        curve.append(dict(tolerance_dex=tolerance, pairs=count, disjoint_spans=packed))
    return dict(closest=ordered[0] if ordered else None, scan=curve)


def assess(table):
    windows, rows = candidates(table)
    return dict(rings=len(table), eligible_windows_by_stride=windows, eligible_pairs=len(rows),
                nominal=summarize(rows, "nominal_dex"), robust=summarize(rows, "robust_dex"),
                pairs=rows)


def analyze(path):
    blob = path.read_bytes()
    if hashlib.sha256(blob).hexdigest() != DIGEST:
        raise ValueError("Unexpected SPARC archive")
    with ZipFile(io.BytesIO(blob)) as z:
        profiles = {name: assess(read_baryons(z, name)) for name in PILOTS}
    threshold = {}
    for metric in ("nominal", "robust"):
        closest = [p[metric]["closest"] for p in profiles.values()]
        threshold[metric] = (None if None in closest else
                             max(p[metric+"_dex"] for p in closest))
    return dict(archive_sha256=DIGEST, disc_ml=DISK_ML.tolist(), bulge_ml=BULGE_ML,
                shared_minimum_for_one_pair_per_pilot_dex=threshold, pilots=profiles,
                scope="Catalogue sampling only. No velocity data, model ranking or beam correction.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    payload = json.dumps(analyze(args.archive), indent=2, allow_nan=False)
    with args.output.open("x") as stream:
        stream.write(payload+"\n")
