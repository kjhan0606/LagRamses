#!/bin/bash
#SBATCH --job-name=rar-g451-visit-diff
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=14G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_visit_diff_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_visit_diff_%j.err
# No integration. Compare the observations before considering cleanup.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_visit_diff.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_visit_diff_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show g451_visit.py >g451_visit.py
for n in 8 32; do
    if [[ $n == 8 ]];then d=$base/runs/g451_visit_8_cegKMLQI;id=1896993;else d=$base/runs/g451_visit_32_OObzpVpu;id=1896994;fi
    grep -Fxq "$id" "$d/claimed/jobid"
    grep -Fxq "G451_VISIT_MEASURED_$n" "$d/COMPLETE"
    grep -Fxq '54df58e1449a956590c55bd80c5ccaa9e843b249' "$d/revision.txt"
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 logs.sha256 raw.sha256)
    sha256sum "$d"/{artifacts.sha256,raw.sha256,logs.sha256} >>parents.sha256
    ln -s "$d" "$n"
done
cmp <(sed -e 's/ngridmax=5000000$/ngridmax=0/' -e 's/npartmax=32000000$/npartmax=0/' 8/effective.nml) 32/effective.nml
cmp 8/ramses_final3d 32/ramses_final3d
cmp 8/zoom_hydro_runtime.sh 32/zoom_hydro_runtime.sh
cmp <(grep ^RAR_ 8/runtime.txt) <(grep ^RAR_ 32/runtime.txt)
cp 8/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
sha256sum job.sbatch revision.txt parents.sha256 *.py >inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_visit.py >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 comparison.json >artifacts.sha256
echo G451_VISITS_COMPARED >COMPLETE
