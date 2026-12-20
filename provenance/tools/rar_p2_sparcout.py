"""Within-galaxy matches in SPARC from signed Newtonian baryonic forces."""
import csv
from itertools import product
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np

base = Path(sys.argv[1])
data = base/"data/sparc"
pilots = {"DDO154", "NGC2403", "NGC7793"}
with (base/"reports/sparc_rar_galaxy_influence_1266796/leave_one_out.csv").open() as f:
    used = {r["omitted_galaxy"] for r in csv.DictReader(f)}
assert len(used) == 99
catalog = {}
for line in (data/"SPARC_Lelli2016c.mrt").read_text().splitlines()[98:]:
    if not line.strip():
        continue
    # Skip both Vflat fields. Catalogue quality and inclination are ancillary.
    s = line.split()
    name = s[0]
    d, ed, inc, err_inc = [float(s[k]) for k in (2, 3, 5, 6)]
    quality = int(s[17])
    assert d > 0 and ed >= 0 and 0 <= inc <= 90
    catalog[name] = dict(name=name, prior=int(name in used), pilot=int(name in pilots),
                         near=int(d <= 15 and 30 <= inc < 70 and quality in (1, 2)),
                         d=d, ed=ed, inc=inc, err_inc=err_inc, quality=quality, reference=s[18])
assert len(catalog) == 175 and used <= set(catalog) and sum(t["near"] for t in catalog.values()) == 48
# Gas, disc, bulge scale the respective signed squared speeds.
weights = np.array([(1., .5, .7), (1., .3, .7), (1., .7, .7),
                    *product((.8, 1.2), (.3, .7), (.7,)),
                    *product((.8, 1.2), (.3, .7), (.5, .9))])
modes = ("nominal", "disc", "gas_disc", "all_mass")
cuts = ("outer", "window", "distance", "minor30", "window_distance")
hosts, pairs = [], []
with ZipFile(data/"Rotmod_LTG_official.zip") as z:
    files = {Path(m).name.removesuffix("_rotmod.dat"): m for m in z.namelist() if m.endswith("_rotmod.dat")}
    assert files.keys() == catalog.keys()
    for name, host in catalog.items():
        with z.open(files[name]) as f:
            t = np.loadtxt(f, usecols=(0, 3, 4, 5), ndmin=2)
        r, v = t[:, 0], t[:, 1:]
        assert np.all(np.isfinite(t)) and (r > 0).all() and (np.diff(r) > 0).all()
        sq = weights@(v*abs(v)).T
        i, j = np.triu_indices(len(r), 1)
        sel = (r[i] > 7) & (r[j]-r[i] >= 2-1.e-10)
        i, j = i[sel], j[sel]
        a, b = r[i], r[j]
        d, ed = host["d"], host["ed"]
        lower, upper = (d-ed)/d, (d+ed)/d
        window = b <= 10.25
        distance = (a*lower > 7) & ((b-a)*lower >= 2-1.e-10)
        angular = np.rad2deg((b-a)/(1000*d))*3600
        minor = angular*np.cos(np.deg2rad(min(90., host["inc"]+host["err_inc"])))
        flags = dict(outer=np.ones(len(i), bool), window=window, distance=distance,
                     minor30=distance & (minor >= 60.), window_distance=distance & (b*upper <= 10.25))
        pos = (sq[:, i] > 0) & (sq[:, j] > 0)
        delta = np.full(pos.shape, np.inf)
        si, sj = np.nonzero(pos)
        delta[si, sj] = np.log10(sq[si, j[sj]]/sq[si, i[sj]]*a[sj]/b[sj])
        # A ratio of affine forms with positive denominator is bounded by
        # its vertex extrema. All weights are common to both radii.
        mismatch = {m: np.max(abs(delta[:k]), axis=0) for m, k in zip(modes, (1, 3, 7, 15))}
        for prev, nxt in zip(modes, modes[1:]):
            assert (mismatch[nxt] >= mismatch[prev]).all()
        # Additional check of both linear inequalities in acceleration units.
        g0, g1 = sq[:, i]/a, sq[:, j]/b
        np.testing.assert_array_equal(mismatch["all_mass"] <= .03,
            (pos & (g1 <= 10**.03*g0) & (g0 <= 10**.03*g1)).all(axis=0))
        for subset, flag in flags.items():
            hosts.append(dict(**host, subset=subset, geometric=int(flag.sum()),
                              **{m: int((flag & (err <= .03)).sum()) for m, err in mismatch.items()}))
        for k in np.flatnonzero(mismatch["nominal"] <= .03):
            pairs.append(dict(**host, a=a[k], b=b[k], gap_arcsec=angular[k], minor_arcsec=minor[k],
                              **{m: int(f[k]) for m, f in flags.items()},
                              bar_si=sq[0, i[k]]/a[k]*1.e6/3.0856775814913673e19, delta=delta[0, k],
                              **{m: mm[k] for m, mm in mismatch.items()}))
counts = []
for tag, test in [("all", lambda r: True), ("near_nonpilot", lambda r: r["near"] and not r["pilot"]),
                  ("near_new99", lambda r: r["near"] and not r["pilot"] and not r["prior"]),
                  ("outside99", lambda r: not r["pilot"] and not r["prior"])]:
    for subset in cuts:
        block = [r for r in hosts if r["subset"] == subset and test(r)]
        counts.append(dict(group=tag, subset=subset, size=len(block),
                           **{m: sum(r[m] > 0 for r in block) for m in ("geometric", *modes)}))
for name, rows in [("counts", counts), ("hosts", hosts), ("matches", pairs)]:
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
print("SPARC_OUTER_VERIFIED")
