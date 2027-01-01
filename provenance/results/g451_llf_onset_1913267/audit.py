"""Measure a reproducible prefix of the G451 32-rank LLF restart log."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"g451_step621_1804829"))
from check_qumond_cosmo_step import records

BINARY = "96ec3089fe8640418a4833e77914f3137cdb9fa36be64aa2f3d9d6e2260d0892"
DECK = "80933a3005b2fe78c7b05297431f9278785447132f0d4320e1b1489fe81126a4"
ERROR = re.compile(rb"ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|"
                   rb"godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling", re.I)
CLOCK = re.compile(r"Total running time:\s*([.\d]+)\s*s[ \t]*\n")


def log_prefix(run, previous=None):
    names = [f"rank_{i}.log" for i in range(32)]
    assert set(p.name for p in run.glob("rank_*.log")) == set(names)
    logs = {}
    for n, name in enumerate(names):
        with (run/name).open("rb") as stream:
            size = previous[name]["size"] if previous else stream.seek(0, 2)
            assert 0 < size < 16*1024*1024
            stream.seek(0)
            data = stream.read(size)
            assert len(data) == size
        if previous is None:
            data = data[:data.rfind(b"\n")+1]
        assert re.search(rb"HDF5 stellar release local count rank=\s*"+str(n+1).encode()+rb"\s*:",data)
        if ERROR.search(data):
            raise ValueError(f"Production failure marker in {name}")
        logs[name] = dict(size=len(data), sha256=hashlib.sha256(data).hexdigest())
        if n==0:
            main = data.decode()
    if previous is not None:
        assert logs == previous
    return main,logs


def cooling_record_count(block, step, aexp, leaves):
    """The restart and each later update print their own oct hierarchy."""
    levels = [(int(level), int(n)) for level, n in
              re.findall(r"^\s*Level\s+(\d+) has\s+(\d+) grids", block, re.M)]
    grids = dict(levels)
    finest = max(grids, default=0)
    assert 8 <= finest <= 20
    assert [level for level, _ in levels] == list(range(1, finest+1))
    assert all(grids[l] == 8**(l-1) for l in range(1, 9))
    assert all(n > 0 for _, n in levels)
    counts = [dict(re.findall(r"(\w+)=\s*(\S+)", line)) for line in block.splitlines()
              if "[RAR_COOLING_LEVEL]" in line]
    assert [int(c["level"]) for c in counts] == list(range(finest, 7, -1))
    total = 0
    for c in counts:
        level = int(c["level"])
        expected = 8*grids[level] - grids.get(level+1, 0)
        assert int(c["step"]) == step and int(c["nonfinite_cells"]) == 0
        assert math.isclose(float(c["aexp"]), aexp, rel_tol=1e-12)
        assert int(c["leaf_updates"]) == expected >= 0
        total += expected
    assert total == leaves
    return len(counts)


def measure(log, state):
    stamps = list(CLOCK.finditer(log))
    assert stamps
    text = log[:stamps[-1].end()]
    assert "last commit  = 057190887c8c7136747de8c7921b309fee187268" in text
    assert "FFT direct solve DONE" in text and "MUSCL: minmod with sound speed velocity slope limit" in text
    assert re.search(r"RAR_BIRTH_MASK slot=18 min_level=\s*20\s+cut=\s*0[.]500",text)
    labels = list(range(772,772+len(stamps)))
    times = [float(m[1]) for m in stamps]
    assert all(a < b for a,b in zip([0]+times,times))
    def rows(tag):
        data = records(text, "RAR_GLOBAL_INVENTORY_V1"+tag,33)
        assert list(data[:,0]) == labels and all(data[:,2]==18)
        return data
    # At the AGN boundary the merged tree is explicitly traversed only once.
    # After cooling, use gas and tracer totals only, not particle list counts.
    merged = rows("before_agn")
    assert list(map(int,re.findall(r"RAR_MERGED_AGN_INVENTORY_V1 before_agn\s+(\d+)",text))) == labels
    assert all(merged[:,22] == 51043042) and (merged[:,29:31]==0).all()
    gas = rows("after_cooling")
    epochs = [state["aexp"]]+gas[:,1].tolist()
    assert all(math.isclose(x,y,rel_tol=1e-12) for x,y in zip(merged[:,1],epochs))
    assert all(x<y for x,y in zip(epochs,epochs[1:]))
    count = 0
    start = 0
    for step, stamp, row in zip(labels, stamps, gas, strict=True):
        count += cooling_record_count(text[start:stamp.start()], step, row[1], row[21])
        start = stamp.end()
    return dict(updates=len(labels), first_label=labels[0], last_label=labels[-1],
                last_solver_s=times[-1], last_a=epochs[-1], last_z=1/epochs[-1]-1,
                cooling_level_records=count, nonfinite_cooling_cells=0,
                maximum_relative_gas_mass_change=float(max(abs(gas[:,3]/state["gas_mass_box"]-1))),
                maximum_relative_tagged_mass_change=float(max(abs(gas[:,20]/state["tagged_mass_box"]-1))),
                merged_particle_census=dict(last_step=labels[-1], last_a=float(merged[-1,1]),
                    max_stars=int(max(merged[:,24])), max_sinks=int(max(merged[:,32]))))


def audit(root, previous=None):
    assert __debug__
    run = root/"g451_z39_l_1913267"
    parent = root/"g451_step621_l_1804836"
    control = root/"g451_z39_l_1804895"
    state = json.loads((parent/"summary.json").read_text())
    assert state["step"]==772 and state["model"]=="l"
    for f in (run, control):
        data = "output_00004/data_00004.h5"
        assert (f/data).resolve(strict=True)==parent/data
    for name,sha in (("effective.nml",DECK),("ramses_final3d",BINARY)):
        assert (run/name).stat().st_size < 64*1024*1024
        assert hashlib.sha256((run/name).read_bytes()).hexdigest()==sha
    hllc = json.loads((HERE.parent/"g451_hllc_onset_1804895/audit.json").read_text())
    bound = hllc["rejected_lcdm"]["bounds"]
    log,logs = log_prefix(run,previous)
    result=measure(log,state)
    result.update(parent=parent.name, binary_sha256=BINARY, namelist_sha256=DECK,
                  past_hllc_latest_onset=(result["last_label"]>=bound["possible_first_labels"][1]
                                          and result["last_a"]>=bound["a_after_update"][1]),
                  failure_markers_in_visible_prefixes=0, prefixes=logs)
    return result


if __name__=="__main__":
    saved = json.loads(Path(sys.argv[2]).read_text())["prefixes"] if len(sys.argv)==3 else None
    print(json.dumps(audit(Path(sys.argv[1]),saved),indent=2,allow_nan=False))
