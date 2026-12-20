#!/bin/bash
# Called from the empty analysis directory, under the pinned analysis revision.
set -Eeuo pipefail
repo=$1
base=$2
parent_rev=26dbffe2848686cdc0557f095e95118d4e11593f
ln -s "/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_82MvtRxJ" q
ln -s "$base/runs/peak_parent_z9_1795166" l
grep -Fxq 1795165 q/jobid.txt
grep -Fxq "1795166 $parent_rev l" l/AUDITED
for b in q l; do
    (cd "$b"
     test ! -e FAILED
     grep -Fxq "$parent_rev" revision.txt
     grep -Fxq "PARENT_Z9_VERIFIED $b" COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cmp q/job.sbatch <(git -C "$repo" show "$parent_rev:provenance/tools/peak_z9_wide.sbatch")
cmp l/job.sbatch <(git -C "$repo" show "$parent_rev:provenance/tools/peak_parent_z9.sbatch")
cmp l/q_parent.sha256 q/artifacts.sha256
(cd q; sha256sum --strict --status -c logs.sha256)
