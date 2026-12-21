"""Compare two meshes at fixed halo for the published DDO 47 force forecasts."""
import csv
from math import isclose, log10, radians, sin, sqrt
from pathlib import Path


def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with open(path, "x", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    fields = {}
    for path in sorted(Path(".").glob("field_*.csv")):
        for row in read(path):
            if float(row["ml"]) != 1:
                continue
            key = (float(row["inc"]), row["map"], float(row["r"]), int(row["cells"]))
            assert key not in fields
            fields[key] = {name: float(row[name]) for name in ("bar", "q", "vq")}
    assert len(fields) == 3 * 2 * 7 * 2
    rows = []
    dark_fields = {}
    for fit in read("fits.csv"):
        if fit["fit"] != "all":
            continue
        inc, r, model = float(fit["inc"]), float(fit["r"]), fit["model"]
        key = (inc, fit["map"], r)
        coarse, fine = [fields[(*key, n)] for n in (256, 512)]
        assert int(fit["cells"]) == 512 and float(fit["ml"]) == 1
        assert isclose(float(fit["vq"]), fine["vq"], rel_tol=1.e-12)
        # At fixed radius the acceleration and the squared circular speed
        # have the same conversion factor in both fields and on both meshes.
        factor = fine["q"] / fine["vq"]**2
        assert isclose(factor, coarse["q"] / coarse["vq"]**2, rel_tol=1.e-12)
        dark = factor * float(fit["vh"])**2 - fine["bar"]
        assert dark > 0
        halo_key = inc, r, model
        assert isclose(dark_fields.setdefault(halo_key, dark), dark, rel_tol=1.e-12)
        h0, h1 = coarse["bar"] + dark, fine["bar"] + dark
        gap0, gap1 = log10(coarse["q"]/h0), log10(fine["q"]/h1)
        envelope = abs(log10(fine["q"]/coarse["q"])) + abs(log10(h1/h0))
        speed0 = sin(radians(inc)) * (sqrt(h0/factor) - coarse["vq"])
        speed1 = float(fit["los"])
        assert isclose(speed1, sin(radians(inc))*(sqrt(h1/factor) - fine["vq"]), abs_tol=1.e-12)
        rows.append(dict(inc=inc, map=fit["map"], radius_kpc=r, halo=model,
                         coarse_gap_dex=gap0, fine_gap_dex=gap1, grid_envelope_dex=envelope,
                         clears_envelope=abs(gap1)>envelope, same_sign=gap1*gap0>0,
                         coarse_los_kms=speed0, fine_los_kms=speed1))
    assert len({(v["inc"],v["map"],v["radius_kpc"],v["halo"]) for v in rows}) == len(rows) == 126
    write("ring_mesh.csv",rows)
    summary=[]
    for inc,model in sorted({(v["inc"],v["halo"]) for v in rows}):
        sample=[v for v in rows if (v["inc"],v["halo"])==(inc,model)]
        assert len(sample)==14
        summary.append(dict(inc=inc,halo=model,ring_map_pairs=len(sample),
                            clears_envelope=sum(v["clears_envelope"] for v in sample),
                            same_sign=sum(v["same_sign"] for v in sample),
                            coarse_peak_kms=max(abs(v["coarse_los_kms"]) for v in sample),
                            fine_peak_kms=max(abs(v["fine_los_kms"]) for v in sample),
                            peak_grid_shift_kms=max(abs(v["coarse_los_kms"]-v["fine_los_kms"]) for v in sample)))
    write("summary.csv",summary)


if __name__ == "__main__":
    main()
