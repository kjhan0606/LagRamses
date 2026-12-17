#!/bin/bash
#SBATCH --job-name=rar-sink-metal-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_metal_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_metal_audit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass committed smoke-test revision}
build_id=${2:?Pass validated build job ID}
[[ $build_id =~ ^[0-9]+$ ]]
build=$base/builds/g434_sink_append_$build_id
donor=$base/runs/g434_popiii_steps_1752410
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_sink_metal_audit.sbatch")
(cd "$build"; grep -Fxq SINK_APPEND_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$donor"; echo '154c6256b9ed3062ca71617510d95cfcb5c6c8e3498fa425b5c17b05f542d0d7  inputs.sha256' | sha256sum --strict --status -c; sha256sum --strict --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/runs/g434_sink_metal_audit_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf 'smoke_revision=%s\nbuild_revision=%s\n' "$revision" "$(cat "$build/revision.txt")" > revisions.txt
cp "$build/ramses_final3d" .
cp -r "$donor"/{ic3,ic4,ssp} .
metal=$base/runs/g434_birth_domain_1752049
(cd "$metal"; grep -Fxq BIRTH_DOMAIN_CHECK_COMPLETE COMPLETE
  grep -E '  low/ic[34]/ic_pvar_0000(1|3|6)$' inputs.sha256 > "$root/metal_source.sha256"
  test "$(wc -l < "$root/metal_source.sha256")" = 6
  sha256sum --strict --status -c "$root/metal_source.sha256")
for level in 3 4; do
  for field in 00001 00003 00006; do
    cp "$metal/low/ic$level/ic_pvar_$field" "ic$level/ic_pvar_$field"
  done
done
cp "$donor/allow/effective.nml" parent.nml
git -C "$repo" show "$revision:provenance/tools/lcdm_g434_seed_pair.py" > prepare.py
git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_audit.py" > analyze.py
git -C "$repo" show "$revision:provenance/tools/g434_sink_nonzero_metal_check.py" > metal_check.py
python3 -EB prepare.py > effective_paths.txt
for ranks in 1 8; do
  for mode in old new; do
    mkdir "r${ranks}_${mode}"
    cp off/{effective.nml,ic_sink} "r${ranks}_${mode}/"
    sed -i "s/^ nstepmax=4$/ nstepmax=0/" "r${ranks}_${mode}/effective.nml"
    grep -Fxq " nstepmax=0" "r${ranks}_${mode}/effective.nml"
  done
done
printf 'Controlled z=49 CDM+gas loaded-BH pre-enriched Z=2^-26 fixture, old/new order, 1 and 8 ranks; initial step only (nstepmax=0). noutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000. No planned snapshots or backups; free bytes=%s; reserve 2 GiB. Not a production or ownership validation.\n' "$free" > output_policy.txt
sha256sum job.sbatch revisions.txt ramses_final3d output_policy.txt parent.nml prepare.py analyze.py metal_check.py metal_source.sha256 ssp/* ic*/ic_* r*/effective.nml r*/ic_sink > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
export RAR_SINK_POSITION_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_SINK_TREE_AUDIT=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
for ranks in 1 8; do
  for mode in old new; do
    export RAR_SINK_TREE_APPEND_REBUILD=0
    [[ $mode == new ]] && export RAR_SINK_TREE_APPEND_REBUILD=1
    status=0
    (cd "r${ranks}_${mode}"; srun --mpi=pmi2 --nodes=1 --ntasks="$ranks" --cpus-per-task=1 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1) || status=$?
    printf '%s\n' "$status" > "r${ranks}_${mode}/srun.status"
    test "$status" = 0
    grep -Fq 'Sink IC loaded: added=1' "r${ranks}_${mode}/run.log"
    grep -Fq 'Run completed' "r${ranks}_${mode}/run.log"
    grep -Fq 'FFT direct solve DONE' "r${ranks}_${mode}/run.log"
    grep -Fq 'RAR_SINK_CENSUS_V1after_rebuild' "r${ranks}_${mode}/run.log"
    grep -Fq RAR_SINK_TREE_APPEND_MODE_V1 "r${ranks}_${mode}/run.log"
    if [[ $mode == new ]]; then grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 "r${ranks}_${mode}/run.log"; fi
    if grep -Eiq 'failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling' "r${ranks}_${mode}/run.log"; then exit 1; fi
  done
done
sha256sum --strict --status -c inputs.sha256
test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))"
python3 -EB analyze.py . > audit_summary.json
python3 -EB metal_check.py . > metal_summary.json
sha256sum inputs.sha256 audit_summary.json metal_summary.json r*/run.log r*/srun.status r*/sink_tree_audit_rank*.txt > artifacts.sha256
printf '%s\n' 'SINK_TREE_NONZERO_METAL_FIXTURE_VERIFIED_NOT_PRODUCTION' > COMPLETE
