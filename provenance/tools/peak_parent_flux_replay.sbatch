#!/bin/bash
#SBATCH --job-name=rar-flux-replay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_flux_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_flux_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_flux_replay.sbatch")
ref=$base/runs/peak_parent_qstep_1772901
build=$base/builds/peak_parent_flux_1774224
out=$base/runs/peak_parent_flux_replay_b1774224
(cd "$ref"; grep -Fxq Q100_TWO_STEPS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$build"; grep -Fxq FLUX_STAGE_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cd "$out"
mkdir claimed
trap 'touch FAILED' ERR
check=$base/runs/peak_parent_flux_gate_b1774224
(cd "$check"; grep -Fxq FLUX_TWO_STEPS_VERIFIED COMPLETE; sha256sum -c --strict --status artifacts.sha256)
cmp "$build/ramses_final3d" "$check/ramses_final3d"
original=$base/runs/peak_parent_qepoch_1772914
(cd "$original"; sha256sum -c --strict --status inputs.sha256)
cmp effective.nml <(sed 's/^ nstepmax=600$/ nstepmax=311/;s/^ aout=0.020$/ aout=1.1/' "$original/effective.nml")
for file in "$ref"/ic8/ic_* "$ref"/ssp/*; do cmp "$file" "$original/${file#$ref/}"; done
echo '3572b024a694472e86e5ca6e86acc60581ce47c50455c92b115c492e4a08b0e8  effective.nml' | sha256sum -c -
budget=1073741824
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt "$budget"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$SLURM_JOB_ID" > jobid.txt
cp "$build/ramses_final3d" .
ln -s "$ref"/{ic8,ssp} .
echo "$out/effective.nml HLLC 311-step diagnostic replay, dt=0.085. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 zero dumps and backups, budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt jobid.txt ramses_final3d effective.nml output_policy.txt ic8/ic_* ssp/* "$ref/summary.json" "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_TRANSPORT_WORK_SHADOW=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
set +e
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
rc=$?
set -e
echo "$rc" > hydro_exit.txt
test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
sha256sum -c --strict --status inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
grep -hE '^RAR_QUMOND_HLLC_CELL_V1|nonpositive raw evolving gas internal energy|godunov\+sync lev=' rank_*.log > events.txt || true
sha256sum inputs.sha256 effective.nml hydro_exit.txt timing.txt events.txt rank_*.log > artifacts.sha256
echo HLLC_LOGS_CAPTURED > CAPTURED
if ((rc != 0)); then touch FAILED; exit "$rc"; fi
test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 rank_0.log)" -eq 311
echo HLLC_REPLAY_FINISHED > COMPLETE
