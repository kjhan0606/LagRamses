#!/bin/bash
#SBATCH --job-name=rar-qmpi-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_check_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?audit commit}
id=${2:?run id}
[[ "$id" =~ ^[1-9][0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qmpi_check.sbatch")
src=$base/runs/peak_qmpi_$id
root=$base/analysis/peak_qmpi_check_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_dual_restart.py" >fields.py
git -C "$repo" show "$rev:provenance/tools/peak_qmpi_check.py" >ledger.py
(cd "$src";grep -Fxq QUMOND_MPI_POP_EVOLVED COMPLETE
 run_rev=$(cat revision.txt)
 [[ $run_rev =~ ^[0-9a-f]{40}$ ]]
 git -C "$repo" merge-base --is-ancestor "$run_rev" "$rev"
 cmp job.sbatch <(git -C "$repo" show "$run_rev:provenance/tools/peak_qmpi.sbatch")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 initial.sha256 logs.sha256)
ln -s "$src"/{continuous,resume,sources.json} .
sha256sum "$src"/{artifacts.sha256,initial.sha256,logs.sha256} >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
mode=--primordial-mpi
if grep -q '^case=lowz ' "$src/policy.txt"; then mode=--lowz-mpi; fi
"$py" -IsB fields.py "$mode" >fields.json
"$py" -IsB ledger.py >summary.json
if grep -Fxq 'case=lowz build=1791791' "$src/policy.txt";then
    git -C "$repo" show "$rev:provenance/tools/peak_return_precision.py" >precision.py
    "$py" -IsB precision.py "$src/ssp/phase0_yields.dat" >precision.json
fi
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.py fields.json summary.json revision.txt inputs.sha256 >artifacts.sha256
if [[ -s precision.json ]];then sha256sum precision.json >>artifacts.sha256;fi
if grep -q '"conservation_pass": false' summary.json;then
    echo QUMOND_MPI_POP_MEASURED_CONSERVATION_FAILED >COMPLETE
else
    grep -q '"conservation_pass": true' summary.json
    echo QUMOND_MPI_POP_MEASURED >COMPLETE
fi
