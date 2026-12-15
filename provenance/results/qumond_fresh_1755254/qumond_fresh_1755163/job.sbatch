#!/bin/bash
#SBATCH --job-name=rar-qfresh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_fresh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_fresh_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1755163
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_fresh.sbatch")
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    grep -Fxq source=d8827b5d2d8f4f76b336453711cae25978003a33 revisions.txt
    grep -Fxq popiii=1 revisions.txt
    grep -Fxq adaptive=1 revisions.txt
    sha256sum PAYLOAD.sha256
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/runs/qumond_fresh_1755163
cd "$root"
mkdir execution
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
echo '103dbdde1d507ea50c92c80b1c9f0c594334b63b663e6a9859b06edc096d89d4  decks.sha256'|sha256sum -c --status
sha256sum -c --status decks.sha256
cmp prior/effective.nml original/prior/effective.nml
parent=$base/runs/qumond_seed_1753065
(cd "$parent"; grep -Fxq PAIR_EXECUTION_COMPLETE COMPLETE
 echo '234e811eccf7e31207d77fed4f8c8a8b1791f6e8f1f1279d557032a7fbf7cb39  inputs.sha256' |sha256sum -c --status
 sha256sum -c --status inputs.sha256)
cp "$0" job.sbatch
cp "$build"/{revisions.txt,ramses_final3d} .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256"|sha256sum -c --status
exe=$root/ramses_final3d
grep -aFq RAR_QUMOND_FRESH_V1 "$exe"
printf 'runner_sha=%s\njob=%s\n' "$1" "$SLURM_JOB_ID" >> revisions.txt
git -C "$repo" archive "$1" provenance/tools/qumond_fresh.py tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py |tar -xf -
py=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1
"$py" -EB provenance/tools/qumond_fresh.py prepare "$parent"
printf '%s\n' "$root"/{original/prior,empty,seed}/effective.nml > effective_namelist_paths.txt
printf 'Fixed AMR baryon only, eight steps each, a=0.4 loaded and a=0.02 no loaded BH. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000, zero dumps and backups, dump bytes=0 free_bytes=%s\n' "$free" > output_policy.txt
sha256sum {original/,}ic*/ic_* {original/,}ssp/* original/prior/ic_sink {original/prior,empty,seed}/effective.nml "$exe" provenance/tools/*.py tests/*.py > inputs.sha256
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
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1 RAR_QUMOND_EVOLVE_DT=0.05
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 RAR_SINK_SITE_LEDGER=1
for name in original/prior empty seed;do
    sha256sum -c --status inputs.sha256
    folder=$root
    export RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05
    if [[ $name == original/prior ]];then
        folder=$root/original
        export RAR_QUMOND_FRESH_SINK=0 RAR_QUMOND_EVOLVE_DT=0.00025
    else
        test ! -e "$name/ic_sink"
    fi
    export PHASE0_YIELD_TABLE="$folder/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$folder/ssp/snia_effective_ssp_runtime.nml"
    (cd "$name" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    log=$name/run.log
    for marker in "Run completed" RAR_QUMOND_SSP_CLOCK_V1 RAR_NATIVE_SINK_INVENTORY_V1 RAR_NATIVE_SINK_SOURCE_V1 "IC/namelist omega_b consistent"; do
        grep -Fq "$marker" "$log"
    done
    grep -Eq "RAR_COMPOSITE_MODEL_V1[[:space:]]+T[[:space:]]+0" "$log"
    if grep -Eiq 'failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling|\b(nan|infinity)\b' "$log";then exit 1;fi
    test -z "$(find "$name" -maxdepth 2 \( -name 'output_*' -o -name 'backup_*' -o -name '*.h5' \) -print -quit)"
done
sha256sum -c --status inputs.sha256
sha256sum {original/prior,empty,seed}/run.log > logs.sha256
env -u LD_LIBRARY_PATH "$py" -EB provenance/tools/qumond_fresh.py audit > report.json
sha256sum inputs.sha256 logs.sha256 revisions.txt job.sbatch report.json output_policy.txt effective_namelist_paths.txt > results.sha256
echo QUMOND_FRESH_COMPLETE > COMPLETE
