#!/bin/bash
#SBATCH --job-name=rar-cosmo-step
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_cosmo_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_cosmo_step_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full source revision}
build_mode=${2:-build}
thermal_args=()
cases=(newtonian qumond qumond_half)
steps="2 Newtonian, 2 QUMOND, 4 QUMOND half steps"
cooling_setting='cooling=.false.'
if [[ "$build_mode" == --cooling || "$build_mode" == --cooling-paired || "$build_mode" == --empty-pic ]]; then
    thermal_args=(--cooling)
    if [[ "$build_mode" == --empty-pic ]]; then
        cases=(newtonian qumond newtonian_pic qumond_pic)
        thermal_args+=(--empty-pic)
        steps="2 steps each for Newtonian and QUMOND with PIC off and empty PIC on"
    fi
    if [[ "$build_mode" == --cooling-paired ]]; then
        cases+=(newtonian_half)
        thermal_args+=(--paired)
        steps="2 and 4 steps each for Newtonian and QUMOND"
    fi
    cooling_setting='cooling=.true.'
fi
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_cosmo_step.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
run_kind=qumond_cosmo_step
if [[ "$build_mode" == --regrid ]]; then run_kind=qumond_regrid_step; fi
root=$base/runs/${run_kind}_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
if [[ "$build_mode" == --regrid ]]; then
    printf '%s\n' 'purpose=short noncosmological QUMOND gas evolution with endpoint regridding' \
        'mesh=periodic, levels 3/4, 1 rank, fixed capacity; 24 completed hierarchy steps' \
        'noutput=1 aout=1.1 tout=1e100 foutput=1000000000 fbackup=1000000000' \
        'expected full dumps=0; planned full dump bytes=0; reserve for build and diagnostics=2 GiB' \
        "free_bytes=$free" > output_policy.txt
else
    printf '%s\n' "purpose=short cosmological monatomic gas evolution at z=49; $cooling_setting" \
        'mesh=fixed periodic, levels 3/4/5, 1 rank' "steps=$steps" \
        'noutput=1 aout=1.1 tout=1e100 foutput=1000000000 fbackup=1000000000' \
        'expected full dumps=0; planned full dump bytes=0; reserve for worktree, build, field and kick tables=2 GiB' \
        "free_bytes=$free" > output_policy.txt
fi
test "$free" -gt 2147483648
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$revision"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
# Common modules in the project's radiation-free CPU configuration link these objects.
helpers='dust_pah_atomization.o dust_pah_hydrogen.o dust_pah_live_model.o dust_pah_radiation.o dust_stochastic.o snrt_dust_contract.o snrt_dust_ir.o snrt_moving_scatter.o'
args=(NVECTOR=32 HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 "SNRT_MODOBJ=$helpers")
printf '%s\n' "${args[@]}" > build_options.txt
python=/home/kjhan/miniconda3/bin/python
exe=$root/source/bin/ramses_final3d
build_solver() {
# Reuse the CPU hydro kernel from Grammar build 1602168. Intel's front end
# exceeded 8 GiB for this single file even with optimization disabled.
donor=$base/builds/disc_map_1602168
test -f "$donor/COMPLETE"
test "$(git -C "$donor/source" rev-parse HEAD)" = 29b3889c3d95520f2a027f0f2f10bc41ee1ea1ac
for spec in build_options.txt modules.txt compiler.txt; do cmp "$spec" "$donor/$spec"; done
for src in patch/cuRamses/{umuscl.kjhan,hydro_commons}.f90 \
           patch/lagRamses/{amr_parameters.jaehyun,hydro_parameters,dust_mass_physics}.f90; do
    cmp "source/$src" "$donor/source/$src"
done
kernel=' -c ../patch/cuRamses/umuscl.kjhan.f90 -o umuscl.kjhan.o'
make -n -C source/bin "${args[@]}" umuscl.kjhan.o > kernel_build_plan.txt
grep -F "$kernel" kernel_build_plan.txt > kernel_command.txt
cmp kernel_command.txt <(grep -F "$kernel" "$donor/make.log")
cp "$donor/source/bin/umuscl.kjhan.o" source/bin/
printf '%s  %s\n' 5ccf5ff457a8124952940fbea4157f82053a944f8ecbc0feb67353da0ac797d4 \
    source/bin/umuscl.kjhan.o > hydro_object.sha256
sha256sum -c --status hydro_object.sha256
make -C source/bin -j1 -o umuscl.kjhan.o "${args[@]}" > make.log 2>&1
sha256sum -c --status hydro_object.sha256
env -u LD_LIBRARY_PATH "$python" - "$donor/source/bin" <<'PY'
from pathlib import Path
import sys
for name in ("amr_parameters", "const", "hydro_parameters", "dust_mass_physics"):
    mod = name + ".mod"
    old, new = [(base / mod).read_bytes() for base in (Path(sys.argv[1]), Path("source/bin"))]
    # Intel 2025.3 stores a four-byte build timestamp at offset 48.
    if len(new) < 52 or old[:48] != new[:48] or old[52:] != new[52:]:
        raise ValueError(f"Module interface changed for the archived kernel: {mod}")
PY
}
case "$build_mode" in
    build|--empty-pic|--cooling|--cooling-paired|--regrid) build_solver ;;
    --reuse-1607241)
        built=$base/runs/qumond_cosmo_step_1607241
        built_revision=503c95747d7fafc7108e0c62d1156a5de0a20ce5
        test "$(cat "$built/revision.txt")" = "$built_revision"
        git -C "$repo" diff --quiet "$built_revision" "$revision" -- . ':(exclude)tests' ':(exclude)provenance'
        for spec in build_options.txt compiler.txt modules.txt; do cmp "$spec" "$built/$spec"; done
        sha256sum --status -c "$built/executable.sha256"
        cp "$built/source/bin/ramses_final3d" "$exe"
        printf '%s  %s\n' dd98d3cb6fa56193596c8008b36f92a1e6b80ae2bc024caa8859336390ce1a1e "$exe" | sha256sum --status -c
        printf '%s\n' "$built_revision" > executable_revision.txt
        ;;
    *) echo "Unknown build mode" >&2; exit 2 ;;
esac
sha256sum "$exe" > executable.sha256
test_script=$root/source/tests/check_qumond_cosmo_step.py
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1
unset RAR_QUMOND_STELLAR_SOURCES RAR_QUMOND_SINK_SOURCES RAR_QUMOND_COMPOSITE_CONTINUUM
unset RAR_QUMOND_EMPTY_PIC RAR_QUMOND_STELLAR_PIC RAR_NATIVE_PARTICLE_ROLE RAR_NATIVE_PARTICLE_CLOUD_WIDTH
unset RAR_GLOBAL_INVENTORY RAR_COOLING_COMMIT_LEDGER RAR_QUMOND_COMPOSITE_REGRID
if [[ "$build_mode" == --regrid ]]; then
    mkdir adaptive
    cp source/tests/qumond_regrid_step.nml adaptive/effective.nml
    path=$root/adaptive/effective.nml
    printf '%s\n' "$path" > effective_namelist_paths.txt
    cat output_policy.txt effective_namelist_paths.txt
    sha256sum adaptive/effective.nml > inputs.sha256
    for setting in 'cosmo=.false.' 'hydro=.true.' 'pic=.false.' 'use_mond=.true.' 'use_fftw=.true.' \
            'levelmin=3' 'levelmax=4' 'ngridmax_auto=.false.' 'ic_refmap_fixed=.false.' 'cooling=.false.' \
            'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
            'abort_on_mg_nonconvergence=.true.'; do
        grep -Fxq " $setting" "$path"
    done
    export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_EVOLVE_DT=0.01
    (cd adaptive && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    grep -Fq 'Run completed' adaptive/run.log
    if grep -Eiq 'failed to converge|NaN/Inf detected|QUMOND composite publication failed|FATAL:|ERROR:' adaptive/run.log; then
        touch "$root/FAILED"
        exit 1
    fi
    env -u LD_LIBRARY_PATH "$python" -B source/tests/check_qumond_regrid_step.py adaptive > summary.json
    sha256sum -c --status inputs.sha256
    sha256sum summary.json adaptive/run.log adaptive/composite_*.tsv adaptive/gravity_kicks_*.tsv \
        adaptive/gas_regrid_*.tsv > results.sha256
    printf 'QUMOND_REGRID_STEP_VERIFIED\n' > COMPLETE
    exit 0
fi
env -u LD_LIBRARY_PATH "$python" -B "$test_script" prepare "$root" "${thermal_args[@]}"
if [[ "$build_mode" == --cooling || "$build_mode" == --cooling-paired || "$build_mode" == --empty-pic ]]; then
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1
fi
sha256sum ic*/ic_* */effective.nml > inputs.sha256
for name in "${cases[@]}"; do
    path=$root/$name/effective.nml
    printf '%s\n' "$path" >> effective_namelist_paths.txt
    pic_setting='pic=.false.'
    capacity='nparttot=0'
    if [[ $name == *_pic ]]; then pic_setting='pic=.true.'; capacity='nparttot=4096'; fi
    for setting in 'cosmo=.true.' 'hydro=.true.' "$pic_setting" "$capacity"  "$cooling_setting" 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
            'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
        grep -Fxq " $setting" "$path"
    done
    if [[ "$build_mode" == --cooling || "$build_mode" == --cooling-paired || "$build_mode" == --empty-pic ]]; then
        grep -Fxq " cooling_method='original'" "$path"
        grep -Fxq ' cooling_varmax=256.' "$path"
    fi
done
for name in "${cases[@]}"; do
    unset RAR_QUMOND_EMPTY_PIC
    if [[ $name == *_pic ]]; then export RAR_QUMOND_EMPTY_PIC=1; fi
    export RAR_QUMOND_EVOLVE_DT=0.02
    if [[ $name == *_half ]]; then export RAR_QUMOND_EVOLVE_DT=0.01; fi
    (cd "$name" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    grep -Fq 'Run completed' "$name/run.log"
    grep -Fq 'RAR_QUMOND_EVOLVE_END_V1' "$name/run.log"
    if grep -Eiq 'failed to converge|NaN/Inf detected|QUMOND composite publication failed|FATAL:' "$name/run.log"; then exit 1; fi
    if compgen -G "$name/output_*" >/dev/null || compgen -G "$name/backup_*" >/dev/null; then exit 1; fi
done
env -u LD_LIBRARY_PATH "$python" -B "$test_script" check "$root" "${thermal_args[@]}" > summary.json
sha256sum -c --status inputs.sha256
sha256sum summary.json */run.log */composite_*.tsv */gravity_kicks_*.tsv > results.sha256
if [[ "$build_mode" == --empty-pic ]]; then
    sha256sum *_pic/particle*.tsv >> results.sha256
fi
printf 'COSMO_STEP_VERIFIED\n' > COMPLETE
