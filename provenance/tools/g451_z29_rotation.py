"""Identify the two actual z=29 writers from the original G451 z=39 controller."""
import json
import math
from pathlib import Path
import re


def next_pair(plan, jobs, children, owner, revision):
    if (plan["source_z"] != 39 or plan["paired_analysis"] != owner
            or plan["parents"] != {"l": "1913267", "q": "1910324"}
            or plan["mode"] != "--same-z39"):
        raise ValueError("Unexpected redshift-39 controller or parent snapshots")
    left, right, pair = (jobs[k] for k in ("l", "q", "pair"))
    ids = [left, right, pair, owner, *plan["parents"].values()]
    if len(set(ids)) != len(ids) or not all(re.fullmatch("[1-9][0-9]*", n) for n in ids):
        raise ValueError("Unexpected job identities")
    if any(not math.isclose(plan["models"][m]["policy"]["scheduled_aout"], 1/30, rel_tol=1.e-12)
           for m in ("l", "q")):
        raise ValueError("Wrong redshift for the child snapshots")
    for role in ("l", "q", "pair"):
        entry, = [row for row in children if row["role"] == role]
        if entry["id"] != jobs[role]:
            raise ValueError("Registration and controller job IDs differ")
    qrow, = [row for row in children if row["role"] == "q"]
    advance = plan.get("qumond_advance", {})
    receipt = advance.get("checkpoint_manifest_sha256")
    dependency = f"--dependency=afterok:{owner}:{left}"
    if receipt is None:
        if "checkpoint_manifest_sha256" in qrow:
            raise ValueError("Unexpected QUMOND checkpoint receipt")
        dependency += f":{right}"
    elif (advance.get("job") != right or advance.get("state") != "COMPLETED"
          or advance.get("reused") is not True or qrow.get("status") != "reused"
          or qrow.get("checkpoint_manifest_sha256") != receipt
          or not re.fullmatch("[a-f0-9]{64}", receipt)):
        raise ValueError("Inconsistent QUMOND checkpoint receipt")
    args, = [row["argv"] for row in children if row["role"] == "pair"]
    script = {"paired_epoch_chain": "g451_epoch_chain.sbatch", None: "g451_pair_update.sbatch"}
    if (Path(args[-7]).name != script.get(plan.get("analysis_execution"))
            or args[-6:] != [revision, "z29", owner, revision, left, right]
            or [s for s in args if s.startswith("--dependency=")] != [dependency]):
        raise ValueError("The analysis does not follow both writers")
    return pair


if __name__ == "__main__":
    import sys
    source, owner, revision = sys.argv[1:]
    folder = Path(source)
    print(next_pair(json.loads((folder / "plan.json").read_text()),
                    json.loads((folder / "jobs.json").read_text()),
                    [json.loads(row) for row in (folder / "children.jsonl").read_text().splitlines()],
                    owner, revision))
