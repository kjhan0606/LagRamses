#!/bin/bash
#SBATCH --job-name=rar-qeightnarrow
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_eightnarrow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_eightnarrow_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
root=$base/runs/qumond_l8_narrow_from_1756322
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_eightnarrow.sbatch")
(cd "$parent"
 grep -Fxq QUMOND_FRESH_COMPLETE COMPLETE
 echo '854bfb539a92a8b857fe00674f634d30bf9523d07abcfdc0ccd2796cfe0de968  results.sha256' | sha256sum -c --status
 sha256sum -c --status results.sha256 inputs.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 17179869184
cd "$root"
mkdir execution
trap 'if [[ ! -f COMPLETE ]];then touch REVIEW_REQUIRED;fi' EXIT
echo '94d49e4d175e773e3ef43d0746e9342ab5e37a469ca95333d6ec52d69ab781a0  l8/seed/effective.nml' | sha256sum -c --status
cp "$0" job.sbatch
cp "$parent"/{ramses_final3d,revisions.txt} .
echo '4c027c08225885f8444c2d94a0153883601e404b72cb63498fd8b67e6fad5411  ramses_final3d' | sha256sum -c --status
exe=$root/ramses_final3d
echo "eightnarrow=$1 $SLURM_JOB_ID" >> revisions.txt
git -C "$repo" show "$1:provenance/tools/qumond_liveeight.py" > prepare.py
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -EB prepare.py "$parent"
echo "One fixed hierarchy L3-L8, 16 steps, z49, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. Zero dumps/backups and dump bytes. free_bytes=$free" > output_policy.txt
printf '%s\n' "$root"/l8/seed/effective.nml >> output_policy.txt
sha256sum l*/ic*/ic_* l*/ssp/* l*/seed/effective.nml ramses_final3d job.sbatch revisions.txt prepare.py output_policy.txt > inputs.sha256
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
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0078125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0078125
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1 RAR_QUMOND_EVOLVE_DT=0.025
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 RAR_SINK_SITE_LEDGER=1
export RAR_QUMOND_FRESH_SINK=1
for lev in 8;do
    folder=$root/l$lev
    name=l$lev/seed
    test ! -e "$name/ic_sink"
    sha256sum -c --status inputs.sha256
    export PHASE0_YIELD_TABLE="$folder/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$folder/ssp/snia_effective_ssp_runtime.nml"
    (cd "$name" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    log=$name/run.log
    for marker in "Run completed" RAR_QUMOND_SSP_CLOCK_V1 RAR_NATIVE_SINK_INVENTORY_V1 RAR_NATIVE_SINK_SOURCE_V1 "IC/namelist omega_b consistent"; do
        grep -Fq "$marker" "$log"
    done
    grep -Eq "RAR_COMPOSITE_MODEL_V1[[:space:]]+T[[:space:]]+0" "$log"
    if grep -Eiq '\*\*\* DIAG|failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling|\b(nan|infinity)\b' "$log";then exit 1;fi
    test -z "$(find "$name" -maxdepth 2 \( -name 'output_*' -o -name 'backup_*' -o -name '*.h5' \) -print -quit)"
    grep -Eq "Level +$lev has +[1-9]" "$log"
    test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 "$log")" = 16
    grep -Eq 'Level +8 has +1000 grids' "$log"
    test -s "$name/composite_epoch_00032_leaf.tsv"
    for ledger in "$name"/{particles,sinks}_epoch_00032.tsv; do
        awk 'NR==1 {if($2!="cloud_width" || $3+0!=0.0078125)exit 1}' "$ledger"
    done
    sha256sum "$log" "$name"/*.tsv > "l$lev/tables.sha256"
done
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 l8/tables.sha256 > results.sha256
echo EIGHTNARROW_EXECUTED > COMPLETE
