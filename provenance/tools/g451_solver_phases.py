"""Separate the two QUMOND solve pairs within each warm gas update."""
from pathlib import Path
import json
import sys
import numpy as np

P = "GMRES_PROFILE"
tags = {f"RAR_QUMOND_{v}_V1": v for v in
        (P, "PUBLICATION", "EVOLVE_BEGIN", "EVOLVE_END", "MPI_REGRID")}


def check_sequence(events, steps):
    expected = [P, P, "PUBLICATION"]
    for step in steps:
        expected += ["EVOLVE_BEGIN", P, P, "PUBLICATION", "EVOLVE_END", P, P,
                     "PUBLICATION", "MPI_REGRID", "PUBLICATION", "elapsed"]
    if events[:len(expected)] != expected or events[len(expected):] not in ([], ["EVOLVE_BEGIN"]):
        raise ValueError("unexpected solver timing order")


def profile(path, info, steps):
    records = []
    events = []
    for rank in range(64):
        rows = []
        with (path/f"rank_{rank}.log").open() as stream:
            for line in stream:
                cells = line.split()
                if not cells:
                    continue
                tag = tags.get(cells[0])
                if tag == P:
                    rows.append(list(map(float,cells[2:])))
                if rank == 0:
                    if tag:
                        events.append(tag)
                    if line.strip().startswith("Time elapsed since last coarse step:"):
                        events.append("elapsed")
        records.append(rows)
    check_sequence(events,steps)
    a = np.asarray(records)
    if a.shape != (64,2+4*len(steps),5) or not np.isfinite(a).all() or (a < 0).any():
        raise ValueError("incomplete profile")
    np.testing.assert_equal(a[:,:,0],np.broadcast_to(a[0,:,0],a.shape[:2]))
    np.testing.assert_allclose(a[:,:,1:3].sum(axis=1).max(axis=0),
        [info["max_rank_gmres_seconds"], info["max_rank_preconditioner_seconds"]])
    # Skip the two initial solves and all four solves of the first update.
    warm = a[:,6:,:].reshape(64,len(steps)-1,2,2,5).sum(axis=3)
    mean = warm.mean(axis=(0,1))
    result = dict(wall=info["warm_step_seconds"])
    for name,row in zip(("evolution","regrid"),mean):
        result[name] = dict(zip(("iterations","solver","precondition","operator","orthogonalize"),row.tolist()))
    result["other"] = result["wall"] - float(mean[:,1].sum())
    return result


def measure(root, z):
    data = json.loads((root/"comparison.json").read_text())
    if data["status"]!="verified" or data["ranks"]!=64 or data["checkpoint_redshift"]!=z:
        raise ValueError("unverified benchmark")
    steps = data["completed_steps"]
    assert len(steps)==3 and steps == list(range(steps[0],steps[0]+3))
    arms = {name:profile(root/name,data["arms"][name],steps)
            for method in ("reference","remap") for order in ("first","second")
            for name in [method+"_"+order]}
    return dict(z=z,steps=steps,arms=arms)


if __name__=="__main__":
    print(json.dumps(measure(Path(sys.argv[1]),int(sys.argv[2])),indent=2,allow_nan=False))
