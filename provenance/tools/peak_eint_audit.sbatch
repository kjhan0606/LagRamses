#!/bin/bash
#SBATCH --job-name=rar-eint-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_eint_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_eint_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_eint_audit.sbatch")
out=$base/analysis/peak_eint_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
src=$base/runs/peak_eint_replay_1779838
control=$base/runs/peak_eint_replay_1779815
cmp "$src/effective.nml" <(sed "s/^ slope_type=1$/ slope_type=0/" "$control/effective.nml")
cmp "$src/ramses_final3d" "$control/ramses_final3d"
(cd "$src";sha256sum --strict --status -c inputs.sha256;test -s summary.json
test -z "$(find . -maxdepth 1 -name 'output_*[0-9]' -o -name 'backup_*')"
cmp ramses_final3d "$base/builds/peak_eint_stage_1779808/ramses_final3d")
cp "$src"/{rank_*.log,inputs.sha256,summary.json,effective.nml,timing.txt,revision.txt} .
ln -s "$src/ref" ref
echo "$rev" >audit_revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_eint_replay.py" > audit.py
/home/kjhan/miniconda3/bin/python -IsB audit.py 0 > probe.json
sha256sum inputs.sha256 summary.json effective.nml timing.txt revision.txt audit_revision.txt audit.py rank_*.log probe.json > artifacts.sha256
echo EINT_AUDIT_VERIFIED > COMPLETE
