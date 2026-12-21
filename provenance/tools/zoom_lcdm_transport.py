"""Check thermal alerts in the live z71 LCDM control and the verified restart."""
from pathlib import Path
import hashlib
import json
import math
import re

BASE = Path("/gpfs/kjhan/RAR_QUMOND/runs")
ALERT = re.compile(r"DIAG rank=\s*(\d+) (\S+) lev=\s*(\d+) eint_min=\s*(\S+) neg=\s*(\d+) d=\s*(\S+)")
BEFORE = re.compile(r"RAR_GLOBAL_INVENTORY_V1before_cooling\s+(\d+)\s+(\S+)")
AFTER = re.compile(r"RAR_GLOBAL_INVENTORY_V1after_cooling\s+(\d+)\s+(\S+)")
KEYS = ['aexp_step_limit','pressure_fix','gamma','riemann','slope_type','levelmin','levelmax',
        'interpol_type','cooling','metal','sink_AGN','rt','dust_mass_enabled']


def audit(name):
    folder = BASE/name
    deck = (folder/'effective.nml').read_text()
    params = {k: re.search(r'(?im)^\s*'+k+r'\s*=\s*(\S+)',deck)[1] for k in KEYS}
    assert re.search(r'(?im)^\s*nsubcycle\s*=\s*\d+\*1\s*$',deck)
    ranks = []
    for rank in range(8):
        raw = (folder/f"rank_{rank}.log").read_bytes()
        raw = raw[:raw.rindex(b'\n')+1]
        log = raw.decode()
        if rank == 0:
            root = log
        hits = list(ALERT.finditer(log))
        assert len(hits) == log.count("godunov+sync lev=") + log.count("cooling lev=")
        assert all(int(m[1]) == rank+1 and float(m[4]) < 0 and int(m[5]) > 0
                   and float(m[6]) > 0 for m in hits)
        counts = {}
        for m in hits:
            key = m[2] + "_L" + m[3]
            counts[key] = counts.get(key, 0) + int(m[5])
        ranks.append(dict(rank=rank, size=len(raw), sha256=hashlib.sha256(raw).hexdigest(),
                          records=len(hits), counts=counts,
                          minimum=min((float(m[4]) for m in hits),default=None)))
    # Only rank zero has an update clock. Other ranks can lag due to buffering.
    history = []
    for block in root.split('Total running time:')[:-1]:
        before = BEFORE.findall(block)
        after = AFTER.findall(block)
        if not before and not after:
            assert "godunov+sync lev=" not in block
            continue
        assert len(before)==1 and before == after
        step, a = before[0]
        if history:
            assert int(step) == history[-1]["step"]+1
        hits = list(ALERT.finditer(block))
        assert all(m.end() < BEFORE.search(block).start() for m in hits if m[2]=="godunov+sync")
        history.append(dict(step=int(step), a=float(a), z=1/float(a)-1,
                            negative=sum(int(m[5]) for m in hits if m[2]=="godunov+sync")))
    assert history and all(math.isfinite(r["a"]) for r in history)
    failed = [r for r in history if r["negative"]]
    return dict(name=name, parameters=params, ranks=ranks, root_first=history[0],
                root_last=history[-1], root_first_failure=failed[0] if failed else None,
                root_failed_steps=len(failed), root_completed_steps=len(history),
                negative_cell_updates=sum(sum(r["counts"].values()) for r in ranks))


if __name__ == "__main__":
    reports = [audit(s) for s in ["peak_qpp_p3_z84_l_1793479","peak_qpp_p3_z71_l_1793735",
                                  "g451_first_l_1801736","g434_first_l_1802013"]]
    old, new = reports[:2]
    assert old['parameters']==new['parameters']
    assert old['root_last']['step']+1==new['root_first']['step']
    assert old['negative_cell_updates']==0 and new['root_first_failure']
    for r in reports[2:]:
        assert all(r["parameters"][k] == new["parameters"][k] for k in
                   ("slope_type","riemann","pressure_fix","aexp_step_limit","interpol_type"))
    print(json.dumps(reports, indent=2, allow_nan=False))
