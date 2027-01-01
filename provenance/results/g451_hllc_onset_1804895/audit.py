"""Read the two archived G451 L12 LCDM log sets. No simulation data are read."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

BUILD = "057190887c8c7136747de8c7921b309fee187268"
BINARY = "7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104"
EVENT = re.compile(rb"DIAG rank=\s*(\d+) godunov\+sync lev=\s*(\d+)\s+eint_min=\s*(\S+)\s+neg=\s*(\d+)")
HERE = Path(__file__).resolve().parent


def bounds(first, end, counts):
    """One possible report per rank and base-level update, end excluded."""
    most = max(counts)
    if first >= end or min(counts) < 0 or most > end - first:
        raise ValueError("Inconsistent update or rank counts")
    if not most:
        return None
    return dict(at_least=most, total=end-first, possible_first_labels=[first, end-most])


def scan(run, first, end, target):
    manifest = (run/"inputs.sha256").read_text().splitlines()
    if f"{BINARY}  ramses_final3d" not in manifest:
        raise ValueError("Unexpected binary")
    deck = (run/"effective.nml").read_bytes()
    if f"{hashlib.sha256(deck).hexdigest()}  effective.nml" not in manifest:
        raise ValueError("Unverified effective input")
    config = {line.strip() for line in deck.decode().splitlines()}
    if not {"levelmin=8", "nsubcycle=13*1", "riemann='hllc'", "slope_type=1"} <= config:
        raise ValueError("Unexpected hydro settings")
    paths = [run/f"rank_{r}.log" for r in range(8)]
    if set(paths) != set(run.glob("rank_*.log")):
        raise ValueError("Expected exactly eight rank logs")
    root = paths[0].read_bytes()
    if not re.search(rb"last commit\s*=\s*"+BUILD.encode(), root):
        raise ValueError("Unexpected source version")
    steps = list(map(int, re.findall(rb"Fine step=\s*(\d+)", root)))
    after = [(int(step), float(a)) for step, a in re.findall(
        rb"RAR_GLOBAL_INVENTORY_V1after_cooling\s+(\d+)\s+(\S+)", root)]
    aa = [a for _, a in after]
    if (steps != list(range(first, end+1)) or [n for n, _ in after] != steps[:-1]
            or root.count(b"Total running time:") != end-first
            or not re.search(rb"Fine step=\s*%d\b[^\n]*\n\s*Run completed" % end, root)
            or not all(0 < a < b for a, b in zip(aa, aa[1:]))
            or not math.isclose(aa[-1], target, rel_tol=1e-12)):
        raise ValueError("Incomplete, overlapping or unexpected history")
    counts, digests, visits = {}, {}, 0
    for r, path in enumerate(paths):
        data = path.read_bytes() if r else root
        if not re.search(rb"HDF5 stellar release local count rank=%d\s*:" % (r+1), data):
            raise ValueError(f"Rank header mismatch in {path}")
        events = EVENT.findall(data)
        if (len(events) != data.count(b"godunov+sync")
                or any(int(rank) != r+1 or int(level) != 8 or not float(e) < 0 or int(n) < 1
                       for rank, level, e, n in events)):
            raise ValueError(f"Unidentified event in {path}")
        visits += sum(int(n) for _, _, _, n in events)
        counts[path.name] = len(events)
        digests[path.name] = hashlib.sha256(data).hexdigest()
    result = dict(run=run.name, update_range_inclusive=[first, end-1], updates=end-first,
                  reports=sum(counts.values()), visits=visits, per_rank=counts,
                  bounds=bounds(first, end, counts.values()), logs_sha256=digests)
    if result["bounds"]:
        lo, hi = result["bounds"]["possible_first_labels"]
        result["bounds"]["a_after_update"] = [aa[lo-first], aa[hi-first]]
        result["bounds"]["z_after_update"] = [1/aa[i-first]-1 for i in (lo, hi)]
    if counts["rank_0.log"]:
        before = root[:EVENT.search(root).start()]
        result["first_root_label"] = int(re.findall(rb"Fine step=\s*(\d+)", before)[-1])
    return result


def audit(runs):
    parent, old = runs/"g451_step621_l_1804836", runs/"g451_z39_l_1804895"
    boundary = json.loads((parent/"summary.json").read_text())
    policy = json.loads((old/"policy.json").read_text())
    if (boundary["step"] != 772 or policy["start_step"] != boundary["step"]
            or boundary["aexp"] != policy["start_aexp"] or policy["scheduled_aout"] != .025
            or not (old/"output_00004/data_00004.h5").samefile(parent/"output_00004/data_00004.h5")):
        raise ValueError("The two records do not share a restart")
    prior = scan(parent, 572, 772, boundary["aexp"])
    original = scan(old, 772, 1020, .025)
    saved = json.loads((HERE.parent/"g451_z39_q_diagnosis_1913386/result.json").read_text())["rejected_lcdm"]
    if (prior["reports"] or original["per_rank"] != saved["per_rank"]
            or original["visits"] != saved["per_level"]["8"]["counted_cells"]):
        raise ValueError("Log counts differ from the original diagnosis")
    return dict(build=BUILD, binary_sha256=BINARY, parent=prior, rejected_lcdm=original)


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), indent=2, allow_nan=False))
