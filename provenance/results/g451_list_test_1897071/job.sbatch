#!/bin/bash
#SBATCH --job-name=rar-g451-list-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_list_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_list_test_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_list_test.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_list_test_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
d=$base/runs/g451_scale_l_Z6yTUWH0
audit=$base/analysis/g451_l32_lists_1896924
grep -Fxq 1896315 "$d/claimed/jobid"
grep -Fxq G451_L32_PARTICLE_LISTS_CHECKED "$audit/COMPLETE"
(cd "$audit";sha256sum --strict --status -c artifacts.sha256 parents.sha256 inputs.sha256 trees.sha256)
(cd "$d";sha256sum --strict --status -c inputs.sha256 logs.sha256 parents.sha256)
sha256sum "$audit"/{artifacts.sha256,parents.sha256} "$d"/{comparison.json,logs.sha256,inputs.sha256,baseline.json} >parents.sha256
cp "$d"/{rank_0.log,layout.json,reference.txt,check_grafic_zoom_reader.py,check_qumond_cosmo_step.py,zoom_resume.py} .
cp "$d/baseline.json" archived_baseline.json
cp "$d/comparison.json" original.json
ln -s "$d/output_00003/data_00003.h5" checkpoint.h5
ln -s "$base/runs/g451_extend_l_1804770/rank_0.log" prior.log
for name in g451_scale.py g451_list_test.py;do show "$name" >"$name";done
sha256sum job.sbatch revision.txt parents.sha256 *.py rank_0.log reference.txt layout.json archived_baseline.json original.json >inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_list_test.py >tests.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 tests.json original.json comparison.json >artifacts.sha256
echo G451_LIST_REGRESSION_CHECKED >COMPLETE
