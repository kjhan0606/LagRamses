"""Repeat the two verified byte-range reads. Keep only the needed cylindrical variables."""
import csv
from pathlib import Path
import numpy as np

# Use the exact pinned reader from 1797976_2, without rerunning its top-level loop.
code = Path("series.py").read_text()
marker = 'with open("ranges.tsv","x") as ledger:'
assert code.count(marker)==1
exec(compile(code.split(marker)[0],"series.py","exec"))
assert name=="m11b"
past = {}
with open("ranges.tsv","x") as ledger:
    for j in (599,598):
        z = read_epoch(j,ledger)
        process(j,z)
        h = z[:,:3]@normal
        plane = z[:,:3]-h[:,None]*normal
        radius = np.linalg.norm(plane,axis=1)
        use = (radius>5)&(radius<13)&(abs(h)<6)
        rv = np.sum(plane*z[:,4:7],axis=1)
        past[f"s{j}"] = np.column_stack([radius,h,z[:,3],z[:,7],rv])[use]
        assert np.isfinite(past[f"s{j}"]).all()
        print(j,use.sum(),flush=True)
with open("previous.csv") as f:
    original = [t for t in csv.DictReader(f) if int(t["j"])!=600]
assert len(original)==len(epochs_out)==216
for row,oldrow in zip(epochs_out,original,strict=True):
    for key,value in row.items():
        if key=="tracer":
            assert value==oldrow[key]
        else:
            np.testing.assert_allclose(value,float(oldrow[key]),rtol=1.e-11)
def ledger_rows(file):
    return sorted(s for s in Path(file).read_text().splitlines() if "snapshot_600.hdf5" not in s)
assert ledger_rows("previous.tsv")==ledger_rows("ranges.tsv")
np.savez("past.npz",**past)
print("M11B_PAST_VERIFIED")
