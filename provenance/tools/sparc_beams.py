"""Re-rank disjoint matched triplets after imposing angular separation."""
import csv
import hashlib
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from sparc_matched import DIGEST, catalog_rows, screen, write_csv

# See provenance/results/sparc_beam_inputs/README.md. KK98 is a best case.
LIMITS = {"UGC00731": 30, "UGC07524": 30, "KK98-251": 10}


def select(name, pairs, tau, projection, width):
    accepted = [p for p in pairs if p["mismatch"] <= tau and p["floor"] > 0]
    kept = [p for p in accepted if p[projection] >= width]
    best = max(kept, key=lambda p: (p["floor"], -p["mismatch"]), default={})
    return dict(galaxy=name, tau=tau, projection=projection, width=width,
                before=len(accepted), after=len(kept),
                widest=max((p[projection] for p in accepted), default=None),
                **{k: best.get(k) for k in ("floor","mismatch","r1","r2","r3","r4","r5","r6")})


def run(data, out):
    previous = Path(__file__).parents[1]/"results/sparc_matched_1753798/products/inventory.csv"
    with previous.open() as f:
        prior = {r["galaxy"]: r for r in csv.DictReader(f)
                 if r["nearby"] == "True" and r["pilot"] == "False" and float(r["tau"]) == .03}
    assert len(prior) == 45
    cat = catalog_rows((data/"SPARC_Lelli2016c.mrt").read_text())
    archive = data/"Rotmod_LTG_official.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == DIGEST
    inventory, details = [], []
    with ZipFile(archive) as z:
        files = {Path(f).name.removesuffix("_rotmod.dat"): f for f in z.namelist() if f.endswith("_rotmod.dat")}
        for name, old in prior.items():
            with z.open(files[name]) as f:
                table = np.loadtxt(f, usecols=(0,3,4,5), ndmin=2)
            pairs = []
            rows = list(screen(name, table, *cat[name][:3], all_pairs=pairs))
            now = next(r for r in rows if r["tau"] == .03)
            assert all(str(v) == old[k] if v is not None else old[k] == "" for k,v in now.items()), name
            for p in pairs:
                p["major"] = p["min_spacing_arcsec"]
                p["minor"] = p["major"] * np.cos(np.deg2rad(p["inc"]))
                assert 0 < p["minor"] <= p["major"]
                if p["mismatch"] <= .03 and p["floor"] > 0:
                    details.append(p)
            for tau in (.01,.02,.03):
                for axis in ("major","minor"):
                    for width in (0,5,10,15,20,30,60):
                        inventory.append(select(name, pairs, tau, axis, width))
    selected = [p for p in inventory if p["tau"] == .03 and p["before"] and
                p["width"] == LIMITS.get(p["galaxy"], 0)]
    assert len(selected) == 10
    summary = []
    for axis in ("major","minor"):
        for width in (0,5,10,15,20,30,60):
            rows = [p for p in inventory if p["tau"] == .03 and p["projection"] == axis and
                    p["width"] == width and p["after"]]
            summary.append(dict(projection=axis, width=width, galaxies=len(rows),
                                pairs=sum(p["after"] for p in rows),
                                names=" ".join(r["galaxy"] for r in rows)))
    assert summary[0]["pairs"] == len(details)
    out.mkdir()
    for name, rows in (("summary",summary),("selection",selected),("inventory",inventory),("pairs",details)):
        write_csv(out/(name+".csv"),rows)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
