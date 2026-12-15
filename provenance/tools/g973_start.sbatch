#!/bin/bash
#SBATCH --job-name=rar-g973-start
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_start_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_start_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/lcdm_g973_l12_1757119
root=$base/runs/lcdm_g973_start_1757330
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/g973_start.sbatch")
cd "$root"
grep -Fxq G973_STAGED_ONLY STAGED
test ! -e STAGE_FAILED
test ! -e zoom/run.log
mkdir execution
trap 'if [[ ! -f COMPLETE ]];then touch "$root/REVIEW_REQUIRED";fi' EXIT
echo '0ebb726257160939301be9647e6fb798a322b1a549a46de8829cbdeae05cc673  stage.sha256' |sha256sum -c --status
sha256sum -c --status stage.sha256
(cd "$ic" && sha256sum -c --status "$root/zoom/selected_inputs.sha256")
test -z "$(find zoom -maxdepth 1 ! -name zoom ! -name 'ic[89]' ! -name 'ic1[012]' ! -name effective.nml ! -name selected_inputs.sha256 -print -quit)"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
echo "job=$SLURM_JOB_ID runner=$1 free_bytes=$free" > run_revision.txt
cp "$0" job.sbatch
sha256sum job.sbatch run_revision.txt stage.sha256 > launch.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -EB provenance/tools/g973_start.py check "$ic"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_IC_DENSITY_DIAGNOSTICS=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
(cd zoom && srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1)
sha256sum -c --status launch.sha256 stage.sha256
(cd "$ic" && sha256sum -c --status "$root/zoom/selected_inputs.sha256")
test -z "$(find zoom \( -name 'output_*' -o -name 'backup_*' -o -name '*.h5' \) -print -quit)"
sha256sum launch.sha256 zoom/run.log > raw.sha256
env -u LD_LIBRARY_PATH "$py" -EB provenance/tools/g973_start.py audit > analysis.log
sha256sum raw.sha256 analysis.log audit.json > artifacts.sha256
sha256sum -c --status artifacts.sha256 raw.sha256
echo G973_STARTUP_ONLY > COMPLETE
