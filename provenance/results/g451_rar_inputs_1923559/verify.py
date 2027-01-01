"""Check the archived G451 and SPARC measurements without simulation files."""
from collections import defaultdict
from math import expm1, isclose, log10, sqrt
from statistics import median
from pathlib import Path
import json


def close(a, b):
    if not isclose(a, b, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError((a, b))


def sparc(grid, table):
    if (grid["selected"], grid["strict_rows"], len(grid["intervals"])) != (2700, 2694, 10):
        raise ValueError("Incorrect SPARC catalogue")
    sizes = defaultdict(list)
    first_apertures = {}
    if len(table) != 50:
        raise ValueError("Missing apertures")
    for i, interval in enumerate(grid["intervals"]):
        lo, mid, hi = xs = interval["log_gbar"]
        close(lo, -12.5+i/4)
        close(hi, lo+.25)
        close(mid, (lo+hi)/2)
        ref = [log10(10**x / -expm1(-sqrt(10**x / 1.2e-10))) for x in xs]
        for a, b in zip(ref, interval["empirical_log_g"], strict=True):
            close(a, b)
        names = set()
        measurements = [r for r in table if r["log_gbar"] == xs]
        if [r["radius_kpc"] for r in measurements] != [4., 8., 12., 16., 20.87]:
            raise ValueError("Missing radius")
        for row in measurements:
            if "NGC2403" in row["added"]:
                first_apertures[lo] = row["radius_kpc"]
            if names.intersection(row["added"]):
                raise ValueError("Galaxy entered twice at the same acceleration")
            names.update(row["added"])
            if len(names) != row["galaxies"] or row["common_ml"] > len(names):
                raise ValueError("Inconsistent SPARC selection")
            sizes[row["radius_kpc"]].append(len(names))
        if names != set(interval["strict_rows"]):
            raise ValueError("Source IDs disagree at the outer aperture")
        if measurements[-1]["common_ml"] != len(interval["paired_rows"]):
            raise ValueError("Inconsistent common sample")
        s = interval["strict"]
        if names:
            vals = [r["log_obs"] for r in interval["strict_rows"].values()]
            close(median(m-ref[1] for _, m, _ in vals), s["residual_dex"][1][1])
            change = median((a-ref[0])-(b-ref[2]) for a, _, b in vals)
            close(change, s["outer_minus_inner_dex"][1])
            close(change, measurements[-1]["change_dex"][1])
        if interval["paired_rows"]:
            shifts = [r["log_obs_ml07"][1]-r["log_obs"][1]
                      for r in interval["paired_rows"].values()]
            close(median(shifts), interval["paired_ml07_minus_ml05_dex"]["at_samples"][1][1])
    if first_apertures != {-11.25: 20.87, -11.: 16., -10.75: 12., -10.5: 8.}:
        raise ValueError("NGC 2403 aperture labels disagree")
    print("SPARC galaxies per interval in order of increasing acceleration")
    for r in sizes:
        print(r, *sizes[r])


def particles(census, old):
    if census["model"] != "l" or census["reproduced_apertures"] != 12:
        raise ValueError("Invalid CDM measurement")
    print("Centre label, R in proper kpc, fine count, coarse count, coarse mass percentage")
    for peak in ("l", "q"):
        values = census["profiles"][peak]
        if [row["radius_kpc"] for row in values] != [.25, .5, 1., 2., 4., 8., 12., 16., 20.87]:
            raise ValueError("Incomplete profile")
        prev = [0, 0]
        for i, row in enumerate(values):
            fine, coarse = [row[k+"_cdm_count"] for k in ("fine", "coarse")]
            frac = row["coarse_cdm_fraction"]
            if i < 6:
                expected = old["models"]["l"]["peak_apertures"][peak][i]
                for k, v in row.items():
                    if k == "coarse_cdm_fraction":
                        close(v, expected[k])
                    elif v != expected[k]:
                        raise ValueError("Earlier aperture disagrees")
            if fine < prev[0] or coarse < prev[1] or not 0 <= frac <= 1:
                raise ValueError("Invalid enclosed counts")
            if not coarse:
                close(frac, 0.)
            elif frac+1e-6 < 8*coarse/(fine+8*coarse):
                raise ValueError("Inconsistent coarse mass")
            prev = [fine, coarse]
            print(peak, row["radius_kpc"], fine, coarse, f"{100*frac:.6f}")


if __name__ == "__main__":
    def read(name):
        return json.loads(Path(name+".json").read_text())
    sparc(read("reference"), read("coverage"))
    particles(read("apertures"), read("resolution"))
