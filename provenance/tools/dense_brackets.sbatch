#!/bin/bash
#SBATCH --job-name=rar-bracket-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dense_brackets_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dense_brackets_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dense_brackets.sbatch")
d=$base/analysis/dense_brackets_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only short gas evolution verification. No GRAFIC or RAMSES outputs." > policy.txt
last=${2:-5}
case "$last" in
    5) src=$base/analysis/dense_audit_1759197
       digest=d21d62ce3574dfc277437ad04a42b1b66ae4d372672b3809048b2f1247a84981 ;;
    6) src=$base/analysis/dense_audit_1759401
       digest=8757cebf7d120ddf59b2511ccfc62706430eff74c301de8eb87f586e45ad9949 ;;
    *) exit 2 ;;
esac
check() {
    (cd "$src";grep -Fxq DENSE_SEED_COMPARISON COMPLETE
     grep -Fxq "$last" last.txt
     echo "$digest  artifacts.sha256" |sha256sum -c --status
     sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
    (cd "$base/runs/paired_dense_1759177";sha256sum -c --status stage.sha256 {4,5}/{qumond,newtonian}/raw.sha256)
    if [[ "$last" = 6 ]];then
        (cd "$base/runs/paired_dense_1759177";sha256sum -c --status 6/{newtonian,qumond}/raw.sha256)
        (cd "$base/runs/paired_grid64_from_1758659";sha256sum -c --status {lcdm,qumond,newtonian}/raw.sha256)
    fi
    (cd "$base/runs/paired_sonic_from_1757995";sha256sum -c --status raw.sha256)
    (cd "$base/runs/paired_mesh_from_1758414";sha256sum -c --status {lcdm,qumond,newtonian}/raw.sha256)
}
check
git -C "$repo" show "$rev:provenance/tools/dense_brackets.py" > dense_brackets.py
cp "$src"/{growth.csv,responses.csv,parents.sha256,last.txt} .
if [[ "$last" = 6 ]];then cp "$src/exact.txt" .;fi
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
py=/home/kjhan/miniconda3/bin/python
"$py" -EB dense_brackets.py "$base" "$last" > review.log
"$py" -EB dense_brackets.py |cmp - review.log
check
sha256sum *.txt job.sbatch *.py *.npz *.csv parents.sha256 review.log > artifacts.sha256
echo BRACKET_CHECK > COMPLETE
