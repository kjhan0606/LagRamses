"""Use a manufactured mass grid to exercise eligibility, ordering and the trace interface."""
import math
from pathlib import Path
import tempfile

from lcdm_z0_candidate_lagrangian_trace import shared_anchor_reference
from rar_dwarf_rank import rank, read, write

root = Path(__file__).resolve().parents[1]/"results"
with tempfile.TemporaryDirectory(dir=".") as tmp:
    out = Path(tmp)
    (out/"summary.json").write_text('{"particle_count":134217728}')
    catalogue = []
    for gid in range(1001):
        mass = 1.e10*10**(gid/1250.)
        catalogue.append(dict(group_id=gid,m200c_msun=mass,status="measured_but_provisional",
                              n200c_equiv=mass/1.51e7,hop_particles=1000))
    for j,field in enumerate(("n200c_equiv","hop_particles")):
        copy = dict(catalogue[750], group_id=1001+j,m200c_msun=4.e10)
        copy[field] = 499
        catalogue.append(copy)
    write(out/"candidate_m200c.csv",catalogue[::-1])
    rank(root,out,include_47=True)
    path = out/"shortlist.csv"
    short = read(path)
    keys = sorted(set(row["galaxy"] for row in short))
    assert len(keys)==15 and "DDO52" in keys and not {"DDO154","DDO133","DDO47"}.intersection(keys)
    for key in keys:
        ref, ordered = shared_anchor_reference(path,key,67.36)
        available = [r for r in read(out/"ranges.csv") if int(r["floor"])==500 and
                     (r["target"]==key or (key=="DDO52" and r["target"].startswith("DDO52_")))]
        lo,hi = max(float(r["low"]) for r in available), min(float(r["high"]) for r in available)
        allowed = [r for r in catalogue if min(r["hop_particles"],r["n200c_equiv"])>=500 and lo<=r["m200c_msun"]<=hi]
        nominal = [float(r["nominal"]) for r in available]
        def score(r):
            return max(abs(math.log10(r["m200c_msun"]/m)) for m in nominal), r["group_id"]
        assert ordered==[r["group_id"] for r in sorted(allowed,key=score)[:12]]
    print("Validated all 14 individual rankings and the DDO52 common ranking against independent minimax scores")
    print("Synthetic mass grid only. No selected simulation IDs.")
