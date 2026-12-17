#!/bin/bash
#SBATCH --job-name=rar-sink-consensus
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_consensus_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_consensus_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass committed test revision}
source_id=${2:?Pass successful MPI smoke job ID}
[[ $source_id =~ ^[0-9]+$ ]]
source=$base/runs/g434_sink_append_smoke_$source_id
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_sink_append_consensus.sbatch")
(cd "$source"; grep -Fxq SINK_APPEND_MPI_SMOKE_COMPLETED_NOT_PRODUCTION_VALIDATED COMPLETE; sha256sum --strict --status -c artifacts.sha256; sha256sum --strict --status -c inputs.sha256)
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 2147483648
root=$base/runs/g434_sink_consensus_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$source/ramses_final3d" .
cp -r "$source"/{ic3,ic4,ssp} .
mkdir run
cp "$source/r8_old"/{effective.nml,ic_sink} run/
printf '8-rank mismatch test; rank 0 requests old and ranks 1-7 new. Expect controlled MPI_ABORT before sink rebuild. nstepmax=0; noutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000. No snapshots or backups.\n' > output_policy.txt
printf '%s\n' "$revision" > revision.txt
sha256sum job.sbatch ramses_final3d revision.txt output_policy.txt run/effective.nml run/ic_sink ssp/* ic*/ic_* > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
status=0
(cd run; timeout 120s srun --mpi=pmi2 --nodes=1 --ntasks=8 --cpus-per-task=1 --cpu-bind=cores bash -c 'if [[ $SLURM_PROCID == 0 ]]; then export RAR_SINK_TREE_APPEND_REBUILD=0; else export RAR_SINK_TREE_APPEND_REBUILD=1; fi; exec ../ramses_final3d effective.nml' > run.log 2>&1) || status=$?
printf '%s\n' "$status" > run/srun.status
test "$status" != 0
test "$status" != 124
grep -Fq 'ERROR: inconsistent RAR_SINK_TREE_APPEND_REBUILD or physics eligibility' run/run.log
grep -Fq 'MPI_Abort' run/run.log
sha256sum --strict --status -c inputs.sha256
test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))"
sha256sum inputs.sha256 run/run.log run/srun.status > artifacts.sha256
printf '%s\n' SINK_CONSENSUS_MISMATCH_ABORT_VERIFIED > COMPLETE
