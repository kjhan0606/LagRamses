#!/bin/bash
#SBATCH --job-name=rar-g451-capture-audit
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_capture_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_capture_audit_%j.err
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
cmp "$0" <(show g451_capture_audit.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_capture_audit_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src"
 grep -Fxq 1921491 claimed/id
 grep -Fxq 252 FAILED
 grep -Fxq f64760a2ba5bdd12ecc0588b696d54e482e490d3 revision.txt
 echo '85ee79966de06241784b1d4a8beb1d61ecff09658456964aaa0c0c42cfe300f2  stage.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c stage.sha256 parents.sha256)
sha256sum "$src"/{job.sbatch,FAILED,stage.sha256,parents.sha256,revision.txt,claimed/id} \
    "$src"/{serial,continuous,separated,resume,seeded/run}/rank_*.log \
    "$src"/{serial,continuous,seeded/run}/smbh_capture_ledger_v1.jsonl \
    "$src"/continuous/output_00001/data_00001.h5 "$src"/seeded/run/output_00001/data_00001.h5 \
    "$src"/{continuous,resume,seeded/run}/output_00002/data_00002.h5 >parents.sha256
for name in check_qumond_cosmo_step check_grafic_zoom_reader g451_cooling_reuse_compare \
    g451_q_capture_check validate_smbh_capture_ledger; do
    cp "$src/$name.py" .
    grep -Fxq "$(sha256sum "$name.py")" "$src/stage.sha256"
done
for name in g451_capture_audit test_g451_capture_audit; do show "$name.py" >"$name.py"; done
sha256sum *.py job.sbatch revision.txt >inputs.sha256
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest -v test_g451_capture_audit >tests.txt 2>&1
"$python" -sB g451_capture_audit.py "$src"
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum inputs.sha256 parents.sha256 tests.txt comparison.json seeded.json >artifacts.sha256
echo G451_CAPTURE_DISCREPANCIES_MEASURED >COMPLETE
