#!/bin/bash
#SBATCH --job-name=rar-g434-oct-cap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_oct_capacity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_oct_capacity_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pinned source revision}
script=provenance/tools/g434_oct_capacity.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$script")
parent=$base/runs/qumond_g434_sources_1764616
out=$base/analysis/g434_oct_capacity_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
(cd "$parent"
 grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
sha256sum job.sbatch revision.txt "$parent/artifacts.sha256" "$parent/checkpoint.sha256" > inputs.sha256
sacct -nP -j 1764616 --format JobID,State,NTasks,AllocCPUS,ReqMem,MaxRSS,AveRSS,MaxRSSTask > parent_memory.psv
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB - \
    "$parent/output_00003/data_00003.h5" "$parent/summary.json" <<'PYTHON' > capacity.json
import json
from pathlib import Path
import sys

import h5py
import numpy as np

snapshot, summary = map(Path, sys.argv[1:])
reference = json.loads(summary.read_text())
with h5py.File(snapshot, "r") as h:
    header = h["header"].attrs
    ranks, lo, hi, capacity, step = (
        header[key].item() for key in ("ncpu", "levelmin", "nlevelmax", "ngridmax", "nstep_coarse")
    )
    if (ranks, lo, hi, step) != (16, 8, 13, 24):
        raise ValueError("Unexpected Group 434 checkpoint geometry")
    levels = {}
    for label, group in h["amr"].items():
        level = int(label.removeprefix("level_"))
        owned = group["ngrid_per_cpu"][:]
        if owned.shape != (ranks,) or np.any(owned < 0):
            raise ValueError("Expected one active oct count per owner")
        np.testing.assert_equal(owned.sum(), len(group["xg_1"]))
        levels[level] = owned
    if max(level for level, count in levels.items() if count.sum() > 0) != hi - 1:
        raise ValueError("Budget assumes finest active leaves are one level below the cap")
    active = sum(levels.values())
    # A level-(lo+1) oct replaces one level-lo leaf with eight children.
    leaves = 8**lo + 7 * sum(count.sum() for level, count in levels.items() if level > lo)
    np.testing.assert_equal(leaves, reference["final_leaves"])
    finest_leaves = 8 * levels[hi - 1]
    capacity_remaining = capacity - active
    if np.any(capacity_remaining < 0):
        raise ValueError("Checkpoint ownership exceeds the allocated oct capacity")
    # Count one new oct per refined leaf. Ignore ghosts and assume the
    # checkpoint distribution persists, so these are optimistic ceilings.
    all_refined = active + finest_leaves
    rows = [
        dict(rank=i, active_octs=int(active[i]), finest_leaves=int(finest_leaves[i]),
             free_owned_octs_upper=int(capacity_remaining[i]), full_refinement_octs=int(all_refined[i]))
        for i in range(ranks)
    ]
    print(json.dumps(dict(
        scale_factor=header["aexp"].item(), capacity_per_rank=capacity, total_leaves=int(leaves),
        owned_octs=int(active.sum()), finest_leaves=int(finest_leaves.sum()),
        full_refinement_octs=int(all_refined.sum()), max_full_refinement_octs=int(all_refined.max()),
        full_refinement_leaves=int(leaves + 7 * finest_leaves.sum()),
        maximum_extra_fine_octs_upper_with_fixed_owners=int(np.minimum(capacity_remaining, finest_leaves).sum()),
        rows=rows,
    ), indent=2))
PYTHON
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 parent_memory.psv capacity.json > artifacts.sha256
printf '%s\n' G434_OCT_CAPACITY_VERIFIED > COMPLETE
