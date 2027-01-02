#!/bin/bash
#SBATCH --job-name=rar-g451-capture-rows
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_capture_rows_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_capture_rows_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/runs/g451_q_capture_Uo6Z3rPA
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_capture_rows.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_capture_rows_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
audit=$base/analysis/g451_capture_audit_1924416
(cd "$audit"
 test ! -e FAILED
 grep -Fxq G451_CAPTURE_DISCREPANCIES_MEASURED COMPLETE
 echo 'c956b1d33db222fc76260f6703517bd9fe533f79b538de5286e8cbfb521d39d7  artifacts.sha256' |sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 parents.sha256)
sha256sum "$audit"/{artifacts.sha256,parents.sha256,comparison.json,seeded.json,COMPLETE} >parents.sha256
for f in g451_capture_rows test_g451_capture_rows g451_hilbert g451_repack;do show "$f.py" >"$f.py";done
git -C "$repo" show "$rev:patch/cuRamses/hilbert.f90" >hilbert.f90
sha256sum *.py hilbert.f90 job.sbatch revision.txt >inputs.sha256
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest -v test_g451_capture_rows >tests.txt 2>&1
"$python" -sB g451_capture_rows.py "$src" >rows.json
sha256sum --strict --status -c parents.sha256 inputs.sha256 "$audit/parents.sha256"
sha256sum inputs.sha256 parents.sha256 tests.txt rows.json >artifacts.sha256
echo G451_CAPTURE_PARTICLE_ROWS_MEASURED >COMPLETE
