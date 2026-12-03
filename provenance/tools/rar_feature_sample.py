"""Check support for comparisons at fixed baryonic acceleration and identify external galaxies."""

import argparse
import csv
import io
import itertools
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from sparc_feature_power import SCREEN, sha256


RESULT = Path(__file__).resolve().parents[1] / "results"
PREVIOUS = RESULT / "sparc_feature_power_20261203/summary.json"


def sparc_pairs(root):
    archive = root / "data/sparc/Rotmod_LTG_official.zip"
    previous = json.loads(PREVIOUS.read_text())
    hashes = previous["inputs_sha256"]
    if sha256(archive) != hashes["rotation_model_archive"] or sha256(SCREEN / "ranking.csv") != hashes["baryonic_ranking"]:
        raise ValueError("Input differs from the original SPARC planning pool")
    pool = [row for row in previous["planning_pool_in_baryonic_rank_order"] if row["galaxy"] != "UGCA442"]
    scans = root / "reports/sparc_rar_galaxy_influence_1266796/leave_one_out.csv"
    with scans.open() as stream:
        previously_used = {row["omitted_galaxy"] for row in csv.DictReader(stream)}
    galaxies = {}
    with ZipFile(archive) as z:
        members = {Path(f).name: f for f in z.namelist()}
        for row in pool:
            name = row["galaxy"]
            r, gas, disc, bulge = np.loadtxt(io.BytesIO(z.read(members[name + "_rotmod.dat"])),
                                               usecols=(0, 3, 4, 5), unpack=True)
            middle, = np.flatnonzero(r == row["triplet_kpc"][1])
            gas_force = gas[middle] * abs(gas[middle])
            v2 = (gas_force + np.array([0.3, 0.5, 0.7]) * disc[middle] * abs(disc[middle])
                  + 0.7 * bulge[middle] * abs(bulge[middle]))
            if np.any(v2 <= 0):
                raise ValueError(f"Nonpositive baryonic acceleration for {name}")
            galaxies[name] = {
                "radius_kpc": float(r[middle]),
                "gbar_m_s2": (1e6 / 3.085677581491367e19 * v2 / r[middle]).tolist(),
                "signed_gas_fraction": (gas_force / v2).tolist(),
                "in_previous_population_fit": name in previously_used,
            }
    matches = []
    for tol, mode in itertools.product((0.10, 0.15, 0.20), ("nominal", "common", "independent")):
        pairs = []
        for (a, x), (b, y) in itertools.combinations(galaxies.items(), 2):
            dg = np.abs(np.subtract.outer(np.log10(x["gbar_m_s2"]), np.log10(y["gbar_m_s2"])))
            df = np.abs(np.subtract.outer(x["signed_gas_fraction"], y["signed_gas_fraction"]))
            if mode == "nominal":
                dg, df = dg[1, 1], df[1, 1]
            elif mode == "common":
                dg, df = dg.diagonal(), df.diagonal()
            if np.max(dg) <= tol and np.min(df) >= 0.50:
                pairs.append([a, b])
        matches.append({"max_log_gap_dex": tol, "ml_case": mode, "pairs": pairs})
    return {"population_fit_sha256": sha256(scans), "galaxies": galaxies, "matches": matches}


def little_things_coverage(coordinates, finalrot):
    with coordinates.open() as file:
        rows = list(csv.DictReader(file))
    sparc = [r for r in rows if r["catalogue"] == "SPARC"]
    little = [r for r in rows if r["catalogue"] == "LITTLE THINGS"]
    for group, count in ((sparc, 175), (little, 41)):
        if len(group) != count or len({r["name"] for r in group}) != count:
            raise ValueError("Unexpected coordinate table")
    ra, dec = np.deg2rad([[float(r["ra_deg"]), float(r["dec_deg"])] for r in sparc]).T
    result = []
    with ZipFile(finalrot) as z:
        for row in little:
            a, d = np.deg2rad([float(row["ra_deg"]), float(row["dec_deg"])])
            haversine = np.sin((dec-d)/2)**2 + np.cos(d)*np.cos(dec)*np.sin((ra-a)/2)**2
            sep = 120 * np.rad2deg(np.arcsin(np.sqrt(np.clip(haversine, 0, 1))))
            nearest = int(np.argmin(sep))
            name = row["name"]
            rec = {"galaxy": name, "nearest_sparc": sparc[nearest]["name"],
                   "separation_arcmin": float(sep[nearest]), "within_two_arcmin": bool(sep[nearest] <= 2)}
            stem = name.lower().replace(" ", "") if name != "CVn I dwA" else "cvidwa"
            member = f"finalrot/{stem}_onlinetab.txt"
            if member in z.namelist():
                raw = z.read(member)
                inc, = [float(l.split(":")[1].split()[0]) for l in raw.decode().splitlines()
                        if l.startswith("# Mean Inclination:")]
                radii = np.loadtxt(io.BytesIO(raw), usecols=(1,), ndmin=1)
                rec["iorio"] = {"table": member, "inclination_deg": inc, "n_rings": len(radii),
                                "min_radius_kpc": float(radii.min()), "max_radius_kpc": float(radii.max())}
            result.append(rec)
    return {"finalrot_sha256": sha256(finalrot), "galaxies": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rar_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    coords = RESULT / "rar_feature_sample_20261203/centres.csv"
    report = {"sparc": sparc_pairs(args.rar_root), "little_things": little_things_coverage(
        coords, args.rar_root / "data/littlethings/iorio2017/finalrot.zip")}
    with args.output.open("x") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
