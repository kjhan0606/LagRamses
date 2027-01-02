"""Verify the archived report using the earlier z=39 measurement and manifests."""
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

if not __debug__:
    raise SystemExit("Use Python with assertions enabled")

root = Path(__file__).resolve().parent
ref = json.loads((root.parent/"g451_pair_update_1923299/measurements.json").read_text())["fixed_sites"]
assert (root/"COMPLETE").read_text().strip() == "G451_QFLOW_VERIFIED"
assert (root/"revision.txt").read_text().strip() == "b5c85fee100b951f8173da137d142143326871c8"
for line in (root/"artifacts.sha256").read_text().splitlines():
    digest, name = line.split("  ", 1)
    assert sha256((root/name).read_bytes()).hexdigest() == digest

bill, = [r for r in csv.DictReader((root/"accounting.psv").open(), delimiter="|")
         if r["JobIDRaw"] == "1924594"]
assert bill["State"] == "COMPLETED" and bill["ExitCode"] == "0:0"
assert int(bill["AllocCPUS"]) == 1
data = json.loads((root/"flow.json").read_text())
assert data["model"] == "q" and data["shape"] == [256]*3
epochs = data["epochs"]
assert set(epochs) == {"39", "29"}
expected = {"inside": 2015, "outside": 256**3-2015}
for z in ("39", "29"):
    row = epochs[z]
    for region, size in expected.items():
        counts = row["both"][region]
        assert counts["centres"] == size
        assert all(0 <= v <= size for v in counts.values())
        assert counts["contracting_inward"] <= min(counts["contracting"], counts["slower_inward"])
        assert counts["contracting"] <= counts["slower"]
        assert counts["slower_inward"] <= min(counts["slower"], counts["inward"])
        assert counts["faster_outward"] + max(counts["slower"], counts["inward"]) <= size
    for r, cells in (("2", 33), ("4", 257)):
        s = row["radii"][r]
        assert s["cells"] == cells
        assert sum(c["contracting"] for c in row["both"].values()) <= s["contracting"]
        assert (s["contracting"] > 0) == (s["sites"]["slowest"]["D"] < 0)
        if z == "39" and r == "4":
            baseline = ref["volume"]["results"]["q"]
            assert s["contracting"] == baseline["contracting"]
            assert math.isclose(s["sites"]["slowest"]["D"], baseline["D"]["minimum"], abs_tol=2.e-11)
        for name, xyz in ref["centres"].items():
            p = s["sites"][name]
            assert p["xyz"] == xyz
            assert s["sites"]["strongest"]["C"] >= p["C"]
            assert s["sites"]["slowest"]["D"] <= p["D"]
            if z == "39":
                refsite = ref["expansion"]["q"]["sites"][name+"_"+r]
                for key, field in (("density", "mean_over_cosmic"), ("D", "proper_over_H")):
                    assert math.isclose(p[key], refsite[field], abs_tol=2.e-11)
        print(z, r, "radius_kpc", s["radius_proper_kpc"], "D_min", s["sites"]["slowest"]["D"],
              "contracting", s["contracting"])
        for name in ref["centres"]:
            site = s["sites"][name]
            print(name, *[site[k] for k in ("density", "D", "C")])
    print(z, row["both"])
for key, shifts in data["same_comoving_centres"].items():
    assert min(shifts.values()) >= 0 and sum(shifts.values()) == 256**3
    for z, row in epochs.items():
        assert shifts["both_times"] + shifts["only_z"+z] == sum(c[key] for c in row["both"].values())
    print(key, shifts)
