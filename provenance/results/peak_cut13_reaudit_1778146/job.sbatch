#!/bin/bash
#SBATCH --job-name=rar-cut13-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_reaudit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_reaudit_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cut13_reaudit.sbatch")
out=$base/analysis/peak_cut13_reaudit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_cut13_audit.py" > audit.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
shopt -s nullglob
for pair in q:1778111 n:1778112;do
    m=${pair%:*}
    src=$base/runs/peak_cut13_step_${pair#*:}
    (cd "$src";sha256sum --strict --status -c approved.sha256 inputs.sha256
    outputs=(output_[0-9]* backup_[0-9]*)
    logs=(rank_*.log)
    test "${#logs[@]}" = 16
    test "${#outputs[@]}" = 0
    test "$(du -sb .|cut -f1)" -lt 8589934592
    grep -q 'Run completed' rank_0.log
    for f in rank_*.log;do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f";then exit 1;fi;done)
    mkdir "$m";cd "$m"
    cp "$src"/{effective.nml,timing.txt,output_policy.txt,inputs.sha256} .
    for f in rank_0.log check_qumond_cosmo_step.py check_grafic_zoom_reader.py masks.json reference.json;do ln -s "$src/$f" .;done
    cp ../audit.py .
    sha256sum "$src"/rank_*.log > full.sha256
    /home/kjhan/miniconda3/bin/python -sB audit.py "$m" > summary.json
    sha256sum --strict --status -c full.sha256
    echo "CUT13_STEP_VERIFIED $m" > COMPLETE
    cd ..
done
sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
/home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import json
q,n=[json.load(open(k+'/summary.json')) for k in 'qn']
assert all(q[k]==n[k] for k in ('grids','leaves','aexp'))
PY
sha256sum job.sbatch revision.txt audit.py {q,n}/{effective.nml,timing.txt,output_policy.txt,inputs.sha256,full.sha256,summary.json,COMPLETE} > artifacts.sha256
echo CUT13_PAIR_VERIFIED > COMPLETE
