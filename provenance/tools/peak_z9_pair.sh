#!/bin/bash
# Called from the empty analysis directory, under the pinned analysis revision.
set -Eeuo pipefail
repo=$1
base=$2
parent_rev=26dbffe2848686cdc0557f095e95118d4e11593f
ln -s "/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_82MvtRxJ" q
grep -Fxq 1795165 q/jobid.txt
grep -Fxq "$parent_rev" q/revision.txt
(cd q
 test ! -e FAILED
 grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
cmp q/job.sbatch <(git -C "$repo" show "$parent_rev:provenance/tools/peak_z9_wide.sbatch")
if [[ ${3:-} == q-only ]]; then exit 0; fi
lcdm=6601b4aafa118d77449c9a7a6eff9d07590015bd
ln -s "/gpfs/kjhan/RAR_QUMOND/runs/peak_lwide_parent9_FCvRhcx3" l
grep -Fxq 1798809 l/jobid.txt
grep -Fxq "1798809 $lcdm l parent9" l/AUDITED
grep -Fxq "$lcdm" l/revision.txt
(cd l
 test ! -e FAILED
 grep -Fxq 'PARENT_Z9_VERIFIED l' COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
cmp l/job.sbatch <(git -C "$repo" show "$lcdm:provenance/tools/peak_lwide.sbatch")
cmp l/q_parent.sha256 q/artifacts.sha256
cmp l/gate.sha256 "/gpfs/kjhan/RAR_QUMOND/runs/peak_lwide_gate_40ZP9B19/artifacts.sha256"
cmp l/selection.json q/selection.json
