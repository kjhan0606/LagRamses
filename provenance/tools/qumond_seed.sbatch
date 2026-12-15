#!/bin/bash
#SBATCH --job-name=rar-q-seed
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_seed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_seed_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1753138
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_seed.sbatch")
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    grep -Fxq source=7edbfae676e9c3ef4f22be7397598b9edf57918d revisions.txt
    grep -Fxq popiii=1 revisions.txt
    grep -Fxq adaptive=1 revisions.txt
    sha256sum PAYLOAD.sha256
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
args=()
schedule="a=0.8 fixed QUMOND 2 steps each"
cap=0.0000625
if [[ $# == 2 && $2 == --dense ]]; then
    args=(--dense)
    schedule="a=0.4 compensated peak fixed QUMOND 8 steps each"
    cap=0.00025
elif [[ $# == 2 && $2 == --regrid ]]; then
    args=(--regrid)
    schedule="a=0.4 compensated peak gas mass refinement L3-5 QUMOND 8 steps each"
    cap=0.00025
elif [[ $# != 1 ]]; then exit 2; fi
root=$base/runs/qumond_seed_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cp "$0" job.sbatch
cp "$build"/{revisions.txt,ramses_final3d} .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256"|sha256sum -c --status
printf 'pilot=%s\npayload=%s\n' "$1" "$(sha256sum "$build/PAYLOAD.sha256" | cut -d" " -f1)" >> revisions.txt
git -C "$repo" archive "$1" provenance/tools/{lcdm_g434_seed_pair,qumond_seed}.py |tar -x
parent=$base/runs/qumond_popiii_1752604
(
    cd "$parent"
    echo "e73c7b11c658ce53218e2581cb3402f81fc06e8079a1291b5a84903a95cc901c  inputs.sha256" | sha256sum -c --status
    sha256sum -c --status inputs.sha256
)
exe=$root/ramses_final3d
grep -aFq RAR_QUMOND_SEED_V1 "$exe"
python=/home/kjhan/miniconda3/bin/python
"$python" -B provenance/tools/qumond_seed.py "$parent" "${args[@]}" > effective_namelist_paths.txt
sha256sum ssp/* ic*/ic_* */effective.nml */ic_sink "$exe" > inputs.sha256
printf '%s, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000, zero dumps and backups, dump bytes=0 free_bytes=%s\n' "$schedule" "$free" > output_policy.txt
cat output_policy.txt effective_namelist_paths.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1
unset RAR_QUMOND_EMPTY_PIC RAR_QUMOND_COMPOSITE_REGRID RAR_NATIVE_SINK_CLOUD_WIDTH RAR_NATIVE_PARTICLE_CLOUD_WIDTH
unset RAR_QUMOND_COMPOSITE_OPERATOR RAR_QUMOND_COMPOSITE_SOLVER RAR_QUMOND_COMPOSITE_CONTINUUM
if [[ ${2:-} == --regrid ]]; then
    export RAR_QUMOND_COMPOSITE_REGRID=1
    for name in off on; do
        grep -Fxq " ngridmax_auto=.false." "$name/effective.nml"
        grep -Fxq " interpol_type=0" "$name/effective.nml"
        grep -Fxq " interpol_var=0" "$name/effective.nml"
        grep -Fxq " m_refine=60.,7.02,3*-1." "$name/effective.nml"
    done
fi
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1 RAR_QUMOND_EVOLVE_DT="$cap"
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
for name in off on; do
    sha256sum -c --status inputs.sha256
    (cd "$name" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    log=$name/run.log
    for marker in "Run completed" "Sink IC loaded: added=1" RAR_QUMOND_SEED_V1 RAR_QUMOND_SSP_CLOCK_V1 RAR_NATIVE_SINK_INVENTORY_V1 RAR_NATIVE_SINK_SOURCE_V1; do
        grep -Fq "$marker" "$log"
    done
    grep -Eq "RAR_COMPOSITE_MODEL_V1[[:space:]]+T[[:space:]]+0" "$log"
    if grep -Eiq "failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling" "$log";then exit 1;fi
    test -z "$(find "$name" \( -name 'output_*' -o -name 'backup_*' -o -name '*.h5' \) -print -quit)"
done
sha256sum -c --status inputs.sha256
sha256sum */run.log > results.sha256
echo PAIR_EXECUTION_COMPLETE > COMPLETE
