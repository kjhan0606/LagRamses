"""Replay the ordered field log against the G451 restart and output."""
import gzip
import hashlib
import json
import re
import math
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("Use python without optimization")
here = Path(__file__).resolve().parent
writer = here.parent / "g451_z29_q_1913546"
energy = here.parent / "g451_qumond_energy_1913546"
pub = "RAR_QUMOND_PUBLICATION_V1"
begin = "RAR_QUMOND_EVOLVE_BEGIN_V1"
end = "RAR_QUMOND_EVOLVE_END_V1"
width = {pub: 10, begin: 5, end: 5}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(name):
    return json.loads((writer / name).read_text())


def walk(data, full=False):
    lines = iter(data.splitlines(keepends=True))
    for line in lines:
        words = line.split()
        name = words[0].decode() if words else ""
        if full and name not in width:
            continue
        assert name in width
        while len(words) < width[name]+1:
            more = next(lines)
            line += more
            words.extend(more.split())
        assert len(words) == width[name]+1
        values = tuple(map(float, words[1:]))
        assert all(map(math.isfinite, values))
        yield name, values, line


def same(a, b):
    return math.isclose(a, b, rel_tol=1.e-13, abs_tol=2.e-13)


def replay(data):
    events = iter(walk(data))
    fields = []

    def take(name, step):
        kind, numbers, _ = next(events)
        assert kind == name and numbers[0] == step
        return numbers

    def field(step):
        p = take(pub, step)
        assert p[2] >= 256**3 and all(v.is_integer() and v >= 0 for v in p[2:5])
        assert max(map(abs, p[5:7])) <= 1.e-9
        assert abs(p[7]) <= 1.e-12 and p[9] > 0
        fields.append(p)
        return p

    a, b = read("z39.json"), read("summary.json")
    overlap = read("overlap.json")
    assert a["step"] == overlap["step"] == 779 and b["step"] == 959
    assert all(s["model"] == "q" for s in (a, b, overlap))
    assert same(a["aexp"], 1/40) and same(b["aexp"], 1/30)
    state = field(a["step"])
    assert state[2] == a["leaves"] == overlap["leaves"]
    assert state[9] == overlap["rms_force_restored"]
    assert same(state[9], overlap["rms_force_before"])
    for i in range(a["step"], b["step"]):
        _, t0, dt, tmesh, cells = take(begin, i)
        assert t0 == state[1] == tmesh and cells == state[2] and dt > 0
        first = field(i)
        _, start, stop, advance, mass = take(end, i)
        assert start == t0 and dt == advance and stop > start and same(stop-start, dt)
        assert mass > 0 and first[1] == stop and first[2] == cells
        updated, state = field(i), field(i)
        assert updated[1] == state[1] == stop and updated[2] == state[2]
        assert state[3:5] == (0, 0) and same(updated[9], state[9])
    # The final BEGIN reports the next proposed step after the writer has run.
    _, t0, dt, tmesh, cells = take(begin, b["step"])
    assert t0 == state[1] == tmesh and cells == state[2] and dt > 0
    assert next(events, None) is None
    tail = gzip.decompress((here / "finish.txt.gz").read_bytes())
    assert tail.startswith(b" HDF5 output: output_00006/data_00006.h5")
    assert re.search(rb"Main step= +959 ", tail)
    assert tail.index(begin.encode()) < tail.index(b"Run completed")
    assert list(walk(tail, full=True)) == list(walk(data))[-1:]
    assert state[2] == b["leaves"] and same(mass, b["gas_mass_box"])
    info = gzip.decompress((here / "info_00006.txt.gz").read_bytes())
    assert digest(info)+"  output_00006/info_00006.txt" in (writer / "checkpoint.sha256").read_text().splitlines()
    header = {k.strip(): v.strip() for k, v in (
        line.split("=", 1) for line in info.decode().splitlines() if "=" in line)}
    assert int(header["nstep_coarse"]) == b["step"] and same(float(header["aexp"]), b["aexp"])
    assert same(float(header["time"]), state[1])
    print("intervals", b["step"]-a["step"], "field records", len(fields))
    print("initial and final leaf cells", a["leaves"], b["leaves"])
    print("max absolute relative residuals", *[max(abs(r[i]) for r in fields) for i in (5, 6)])
    print("max absolute relative phantom imbalance", max(abs(r[7]) for r in fields))
    print("min and max gradient norm", min(r[9] for r in fields), max(r[9] for r in fields))
    print("final code time", state[1])


if __name__ == "__main__":
    for name in ("summary.json", "overlap.json", "logs.sha256", "inputs.sha256", "checkpoint.sha256"):
        assert digest((writer / name).read_bytes())+"  "+name in (writer / "artifacts.sha256").read_text().splitlines()
    assert (energy / "binary.sha256").read_text().strip() in (writer / "inputs.sha256").read_text().splitlines()
    path = here / "records.txt.gz"
    if len(sys.argv) == 2:
        log = Path(sys.argv[1]).read_bytes()
        assert digest(log)+"  rank_0.log" in (writer / "logs.sha256").read_text().splitlines()
        excerpt = b"".join(row for _, _, row in walk(log, full=True))
        after = log[log.index(b" HDF5 output: output_00006/data_00006.h5"):]
        for target, content in [(path, excerpt), (here / "finish.txt.gz", after)]:
            if not target.exists():
                with target.open("xb") as f:
                    f.write(gzip.compress(content, mtime=0))
            assert content == gzip.decompress(target.read_bytes())
    else:
        assert len(sys.argv) == 1
    replay(gzip.decompress(path.read_bytes()))
