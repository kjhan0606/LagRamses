#!/bin/bash
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
old=$PWD/runs/lcdm_peak_base_tree_1772761
(cd "$old"; sha256sum --strict --status -c inputs.sha256)
mkdir analysis/base_log_$SLURM_JOB_ID
cd analysis/base_log_$SLURM_JOB_ID
cp "$0" job.sbatch
echo "$REV" > revision.txt
ln -s "$old"/{ic[0-9]*,matched.json,run.log,base,sink_tree_audit_rank*.txt,base_tree_audit_rank*.txt,effective.nml,inputs.sha256} .
for name in lcdm_peak_base_tree lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_g434_metal_layout lcdm_g434_metal_pair g434_sink_tree_summary; do
 git -C "$repo" show "$REV:provenance/tools/$name.py" > "$name.py"
done
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python3
"$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm 49953121 > tree_summary.json
"$py" -B lcdm_peak_base_tree.py original > summary.json
sha256sum run.log > log.sha256
sha256sum job.sbatch revision.txt log.sha256 inputs.sha256 effective.nml *_tree_audit_rank*.txt tree_summary.json summary.json > artifacts.sha256
echo ORIGINAL_FAILURE_REPRODUCED > COMPLETE
