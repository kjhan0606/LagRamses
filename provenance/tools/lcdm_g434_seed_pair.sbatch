#!/bin/bash
#SBATCH --job-name=rar-seed-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1752438
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_seed_pair.sbatch")
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    grep -Fxq source=56bc54a36985661b729756277967e01d8d52e9b9 revisions.txt
    grep -Fxq popiii=1 revisions.txt
    grep -Fxq adaptive=1 revisions.txt
    echo "$2  PAYLOAD.sha256" | sha256sum -c --status
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/runs/g434_seed_pair_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cp "$0" job.sbatch
printf "%s\n" "${3:-default}" > mode.txt
cp "$build"/{revisions.txt,ramses_final3d} .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256"|sha256sum -c --status
printf 'pilot=%s\npayload=%s\n' "$1" "$2" >> revisions.txt
donor=$base/runs/g434_popiii_steps_1752410
(cd "$donor";echo '154c6256b9ed3062ca71617510d95cfcb5c6c8e3498fa425b5c17b05f542d0d7  inputs.sha256'|sha256sum -c --status;sha256sum -c --status inputs.sha256)
cp -r "$donor"/{ic3,ic4,ssp} .
cp "$donor/allow/effective.nml" parent.nml
git -C "$repo" show "$1:provenance/tools/lcdm_g434_seed_pair.py" > prepare.py
python3 -EB prepare.py > effective_paths.txt
printf 'Synthetic z49 CDM plus gas, one loaded BH per case, nstepmax=4\nnoutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000\nzero dumps and backups, planned bytes=0 free_bytes=%s\n' "$free" > output_policy.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_POSITION_LEDGER=1
sha256sum job.sbatch ramses_final3d revisions.txt output_policy.txt effective_paths.txt ssp/* ic*/ic_* */effective.nml */ic_sink prepare.py parent.nml > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1
for run in off on; do
    sha256sum -c --status inputs.sha256
    folder="$root"
    export PHASE0_YIELD_TABLE="$folder/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$folder/ssp/snia_effective_ssp_runtime.nml"
    status=0
    (cd "$run" && srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1) || status=$?
    echo "$status" > "$run/srun.status"
done
sha256sum -c --status inputs.sha256
test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))"
for run in off on;do
    test "$(cat "$run/srun.status")" = 0
    grep -Fq "Sink IC loaded: added=1" "$run/run.log"
    grep -Fq "Run completed" "$run/run.log"
    grep -Fq "FFT direct solve DONE" "$run/run.log"
    grep -Fq "RAR_STELLAR_BIRTH_V1" "$run/run.log"
    if grep -Eiq "failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling" "$run/run.log";then exit 1;fi
done
sha256sum inputs.sha256 */run.log */srun.status > artifacts.sha256
if test -e on/agn_coarse_state_v1.jsonl;then sha256sum on/agn_coarse_state_v1.jsonl >> artifacts.sha256;fi
echo SEED_PAIR_SOLVERS_COMPLETE > COMPLETE
