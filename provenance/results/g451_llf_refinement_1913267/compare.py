"""Compare G451 level occupancy and the cooling operator at the first refinement."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/"g451_llf_onset_1913267"), str(HERE.parents[1]/"tools")]
from audit import BINARY, CLOCK, DECK, log_prefix, records
from g451_live_mesh import LEVEL, MESH, mesh_history
from g451_budget import completed_updates

RUNS = Path("/gpfs/kjhan/RAR_QUMOND/runs")


def history(data, model):
    rows = [dict(step=i, a=a, run_s=t)
            for i,a,t in completed_updates(data.splitlines(keepends=True), model)]
    assert all(y["step"] == x["step"]+1 and x["a"] < y["a"] for x,y in zip(rows, rows[1:]))
    return mesh_history(data, model, rows)


def cooling(text, parent):
    # The mesh at Main step k enters cooling labelled k, which ends at a(k+1).
    gas = records(text, "RAR_GLOBAL_INVENTORY_V1after_cooling", 33)
    merged = records(text, "RAR_GLOBAL_INVENTORY_V1before_agn", 33)
    labels = list(range(parent["step"], parent["step"]+len(gas)))
    assert len(gas) == len(list(CLOCK.finditer(text))) > 0
    for table in (gas, merged):
        assert list(table[:,0]) == labels and all(table[:,2] == 18)
    assert list(map(int, re.findall(r"RAR_MERGED_AGN_INVENTORY_V1 before_agn\s+(\d+)", text))) == labels
    assert all(merged[:,22] == 51043042) and (merged[:,29:31] == 0).all()
    assert (merged[:,[24,32]] == 0).all(), "Analysis is for epochs preceding all stars and sinks"
    init, marker, _ = text.encode().partition(b"Starting time integration")
    assert marker
    meshes = {labels[0]: init}
    for raw, label in MESH.findall(text.encode()):
        assert int(label) not in meshes
        meshes[int(label)] = raw
    assert list(meshes) == labels
    entries = iter(dict(re.findall(r"(\w+)=\s*(\S+)", s))
                   for s in text.splitlines() if "[RAR_COOLING_LEVEL]" in s)
    clocks = iter(dict(re.findall(r"(\w+)=\s*(\S+)", s))
                  for s in text.splitlines() if "[RAR_FRW_CLOCK]" in s)
    fine = []
    nrecords = 0
    maximum = 0.
    start = parent["aexp"]
    for i, step in enumerate(labels):
        a = gas[i,1]
        assert math.isclose(start, merged[i,1], rel_tol=1e-12) and a > start
        pairs = [(int(l),int(n)) for l,n in LEVEL.findall(meshes[step])]
        grids = dict(pairs)
        top = max(grids)
        assert 8 <= top <= 20 and [l for l,_ in pairs] == list(range(1,top+1))
        assert all(grids[l] == 8**(l-1) for l in range(1,9)) and min(grids.values()) > 0
        total = 0
        step_clock = None
        for l in range(top,7,-1):
            c = next(entries, None)
            assert c and (int(c["step"]),int(c["level"])) == (step,l)
            assert math.isclose(float(c["aexp"]), a, rel_tol=1e-12)
            tick = next(clocks, None)
            assert tick and int(tick["level"]) == l
            current = tuple(float(tick[k]) for k in ("end","dt","seconds","endpoint_seconds"))
            assert all(math.isfinite(x) for x in current) and current[0] == float(c["time_code"])
            assert current[1] > 0 and 0 < current[2] < current[3]
            # The pinned deck uses one update per level. A new level must
            # receive the same interval as its parent on its very first call.
            if step_clock is None:
                step_clock = current
            assert current == step_clock
            n = 8*grids[l]-grids.get(l+1,0)
            assert int(c["leaf_updates"]) == n >= 0 and int(c["nonfinite_cells"]) == 0
            hot, cold = int(c["heating_rhs_cells"]), int(c["cooling_rhs_cells"])
            assert min(hot,cold) >= 0 and hot+cold <= n
            plus, minus, actual = (float(c[k]) for k in
                                   ("heating_rhs_code","cooling_rhs_code","committed_energy_code"))
            assert all(math.isfinite(x) for x in (plus,minus,actual)) and min(plus,minus) >= 0
            assert (plus>0) == (hot>0) and (minus>0) == (cold>0)
            discrepancy = abs(plus-minus-actual)
            if plus+minus:
                maximum = max(maximum, discrepancy/(plus+minus))
            else:
                assert actual == 0
            if l > 12:
                fine.append(dict(step=step,level=l,z_start=1/start-1,z_end=1/a-1,
                                 leaves=n,positive=hot,negative=cold,zero=n-hot-cold,
                                 proper_seconds=current[2],committed_code=actual))
            total += n
            nrecords += 1
        assert total == gas[i,21] == merged[i,21]
        start = a
    assert next(entries,None) is None and next(clocks,None) is None
    return dict(first_label=labels[0], last_label=labels[-1], updates=len(labels),
                records=nrecords, max_relative_energy_difference=maximum,
                max_fractional_gas_change=float(max(abs(gas[:,3]/parent["gas_mass_box"]-1))),
                max_fractional_tagged_change=float(max(abs(gas[:,20]/parent["tagged_mass_box"]-1))),
                above_initial_level=fine)


def compare(prefixes=None):
    assert __debug__
    lrun = RUNS/"g451_z39_l_1913267"
    qrun = RUNS/"g451_z39_q_1910324"
    parent = json.loads((RUNS/"g451_step621_l_1804836/summary.json").read_text())
    assert parent["step"] == 772 and parent["model"] == "l"
    for file, digest in (("effective.nml", DECK), ("ramses_final3d", BINARY)):
        assert hashlib.sha256((lrun/file).read_bytes()).hexdigest() == digest
    assert "nsubcycle=13*1" in (lrun/"effective.nml").read_text()
    log, fingerprints = log_prefix(lrun, prefixes)
    last = list(CLOCK.finditer(log))[-1]
    text = log[:last.end()]
    assert "FFT direct solve DONE" in text and "MUSCL: minmod with sound speed velocity slope limit" in text
    checks = cooling(text,parent)
    left = history(text.encode(),"l")
    assert left[-1]["step"] == checks["last_label"]
    with (qrun/"rank_0.log").open("rb") as f:
        raw = f.read(16*1024*1024)
    qsha = hashlib.sha256(raw).hexdigest()
    assert qsha+"  rank_0.log" in (qrun/"logs.sha256").read_text().splitlines()
    right = history(raw,"q")
    assert right[-1]["step"] == 779 and abs(right[-1]["a"]-.025) < 1e-12
    assert all(r["stars"] == r["sinks"] == 0 for r in left+right)
    i = next(i for i,r in enumerate(left) if r["finest_level"] > 12)
    assert i > 0 and left[i]["step"] == checks["above_initial_level"][0]["step"]
    # Use actual bracketing observations. Integer mesh counts cannot be interpolated.
    j = next(j for j,r in enumerate(right) if r["a"] >= left[i]["a"])
    assert j > 0 and right[j-1]["a"] <= left[i]["a"] <= right[j]["a"]
    return dict(lcdm_prefixes=fingerprints, q_log_sha256=qsha, lcdm_cooling=checks,
                lcdm_onset=left[i-1:i+1], qumond_bracket=right[j-1:j+1],
                lcdm_last_mesh=left[-1], qumond_last_mesh=right[-1],
                qumond_max_level=max(r["finest_level"] for r in right))


if __name__ == "__main__":
    saved = json.loads(Path(sys.argv[1]).read_text())["lcdm_prefixes"] if len(sys.argv)>1 else None
    print(json.dumps(compare(saved),indent=2,allow_nan=False))
