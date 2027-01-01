"""Check the archived measurements and print the changes quoted in Paper IV."""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math

root = Path(__file__).resolve().parent


def check(value, reason):
    if not value:
        raise ValueError(reason)


def manifest(filename):
    return {name: digest for digest, name in
            (r.split(maxsplit=1) for r in (root / filename).read_text().splitlines())}


def validate():
    for name in ("artifacts.sha256", "inputs.sha256"):
        for path, expected in manifest(name).items():
            data = (gzip.decompress((root / "replay.log.gz").read_bytes())
                    if path == "replay.log" else (root / path).read_bytes())
            check(hashlib.sha256(data).hexdigest() == expected, path)
    parents = manifest("parents.sha256")
    for model in ("lcdm_peak_l13_ic_1772684", "qumond_peak_l13_ic_1768731"):
        path = f"/gpfs/kjhan/RAR_QUMOND/initial_conditions/{model}/transfer_z99.dat"
        data = gzip.decompress((root / f"transfers/{model}.dat.gz").read_bytes())
        check(hashlib.sha256(data).hexdigest() == parents[path], path)
    check((root / "COMPLETE").read_text().strip() == "G451_IC_DENSITY_GAUGE_VERIFIED", "marker")
    with (root / "accounting.psv").open() as stream:
        row, = csv.DictReader(stream, delimiter="|")
    check((row["JobID"], row["State"], row["ExitCode"]) == ("1919683", "COMPLETED", "0:0"), "Slurm")
    d = json.loads((root / "comparison.json").read_text())
    check(d["redshift"] == 99 and d["box_Mpc_h"] == 25, "geometry")
    for name, info in d["normalization"].items():
        check(info["velocity_identity_relative_l2"] < 6.e-8, name)
        check(math.isclose(info["vfact"] / info["gr_velocity_scale"],
                           info["music_over_gr_velocity_scale"], rel_tol=1e-12), name)
    for n in (256, 8192):
        changes = {}
        for name in ("l", "q"):
            result = d["lattices"][str(n)][name]
            bands = result["bands"]
            check(n == result["mesh"] and
                  sum(b["modes"] for b in bands) == result["modes"] == n**3-1, "mode counts")
            check(bands[0]["modes"] == 26 and bands[0]["k_h_Mpc"] == [0., .5], "first band")
            for item in [result["total"], *bands]:
                r = item["correction_rms_over_synchronous_rms"]
                dv = item["fractional_density_variance_change"]
                dc = item["covariance_change_over_synchronous_rms_product"]
                rho = item["synchronous_density_convergence_correlation"]
                check(r >= 0 and abs(rho) <= 1 and abs(dc) <= r and abs(dv-r*r) <= 2*r,
                      f"inconsistent moments {n} {name}")
            change = result["total"]["fractional_density_variance_change"]
            changes[name] = change
            longwave = bands[0]["fractional_density_variance_change"]
            print(f"{n:4} {name}  all {100*change:+.8f}%  k < 0.5 {100*longwave:+.8f}%")
        ratio = (changes["q"] - changes["l"]) / (1 + changes["l"])
        print(f"  fractional shift of baryon-only / LCDM variance ratio {100*ratio:+.8f}%")


if __name__ == "__main__":
    validate()
