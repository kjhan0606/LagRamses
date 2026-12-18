#!/bin/bash
#SBATCH --job-name=rar-stencil-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_stencil_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_stencil_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_stencil_audit.sbatch")
root=$base/analysis/peak_stencil_audit_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
src=$base/runs/peak_eint_replay_1780161
(cd "$src";sha256sum --strict --status -c inputs.sha256)
ln -s "$base/runs/peak_parent_lepoch_1780046" ref
cmp "$src/ramses_final3d" "$base/builds/peak_stencil_1780151/ramses_final3d"
cp "$src"/{rank_*.log,inputs.sha256,effective.nml} .
sha256sum "$src"/rank_*.log ref/rank_*.log > sources.sha256
git -C "$repo" show "$1:provenance/tools/peak_stencil_check.py" > audit.py
/home/kjhan/miniconda3/bin/python -IsB audit.py > probe.json
sha256sum --strict --status -c sources.sha256
sha256sum inputs.sha256 effective.nml revision.txt job.sbatch audit.py probe.json sources.sha256 rank_*.log > artifacts.sha256
echo STENCIL_AUDIT_VERIFIED > COMPLETE
