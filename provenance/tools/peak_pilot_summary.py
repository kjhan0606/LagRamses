"""Report initial gas flux changes for every preselected pilot and model."""
import csv
import json
from pathlib import Path

with open("pilot.tsv") as f:
    pilots = {r["sample_signs"]: r for r in csv.DictReader(f, delimiter="\t")}
assert len(pilots) == 6
seen = set()
with open("rates.tsv","x") as out:
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow("site zoom flux radius_cells input parent_per_Myr L8_per_Myr L9_per_Myr L10_per_Myr L10_over_parent".split())
    for entry in Path("pairs.txt").read_text().splitlines():
        z, f = entry.split()
        zoom, flux = Path("z"+z), Path("f"+f)
        meta = json.loads((zoom/"summary.json").read_text())
        key = meta["site"]
        pilot = pilots.pop(key)
        assert [int(pilot["i"+a]) for a in "xyz"] == meta["original_xyz"]
        digest = {name: value for value, name in (line.split() for line in (zoom/"products.sha256").read_text().splitlines())}
        for lev in (8, 9, 10):
            path = f"/work/wnoise_{lev:04d}.bin"
            assert digest["q"+path] == digest["l"+path]
            if lev>8:
                assert digest["q"+path] not in seen
                seen.add(digest["q"+path])
        rows = json.loads((flux/"summary.json").read_text())
        assert len(rows)==16
        rates = {(r["radius"], r["model"], r["level"]): r["mean_contrast_rate_per_myr"] for r in rows}
        for radius in (2,4):
            signs = []
            for model in "ql":
                values = [rates[radius,model,l] for l in ("parent",8,9,10)]
                assert all(values)
                writer.writerow([key,z,f,radius,model,*values,values[-1]/values[0]])
                signs.append(["P" if v>0 else "M" for v in values])
            print(key, radius, *["".join(pair) for pair in zip(*signs, strict=True)])
assert not pilots and len(seen)==12
