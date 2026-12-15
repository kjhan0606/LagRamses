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
stellar_cases=(newtonian qumond)
stellar_args=()
if [[ $build_mode == --stellar-zero ]]; then
    build_mode=--stellar
    stellar_cases+=(qumond_zero)
    stellar_args+=(--zero-field)
fi
# Optional arguments 3 and 4 pin the full build and its audited binary.
if (( $# > 2 )); then
    [[ $# == 4 && $build_mode == --stellar && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[0-9a-f]{64}$ ]]
fi
if [[ $build_mode == --stellar && $# == 2 ]] && (( ${SLURM_MEM_PER_NODE:-0} < 32768 )); then
    echo 'Full stellar build needs sbatch --mem=32G --time=02:00:00 or a verified build ID and SHA256.' >&2
    exit 2
fi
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
if [[ "$build_mode" == --stellar ]]; then
    run_kind=qumond_cosmo_stellar
    cooling_setting='cooling=.true.'
    steps="4 steps each for Newtonian baryons and QUMOND, stellar returns, metals, no AGN/dust/RT. Cases: ${stellar_cases[*]}"
fi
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
source "$root/source/provenance/tools/rar_uniform_cpu_build.sh"
case "$build_mode" in
    --stellar)
        if (( $# == 4 )); then
            reuse_full_cpu_solver "$3" "$4"
            build_log="$(cat executable_origin.txt)/make.log"
        else
            # The 1602168 hydro object predates the current AMR parameter module.
            test ! -e "$exe"
            make -j1 -C source/bin "${args[@]}" > make.log 2>&1
            printf '%s\n' "$revision" > executable_revision.txt
            build_log=make.log
        fi
        test -x "$exe"
        for unit in lagRamses/{init_time.kjhan,star_formation.kjhan,stellar_ramses_runtime,qumond_composite_runtime} cuRamses/{umuscl.kjhan,cooling_fine.kjhan}; do
            line=$(grep -F -- "-c ../patch/$unit.f90 -o ${unit##*/}.o" "$build_log")
            [[ "$line" != *$'\n'* ]]
            for flag in -DNDIM=3 -DNPRE=8 -DNVAR=18 -DNENER=0 -DUSE_FFTW -DHDF5 -DPHASE0_STELLAR_ENRICHMENT; do
                [[ " $line " == *" $flag "* ]]
            done
            if grep -Eq -- ' -D(SNRT|DUST_LIVE|USE_CUDA)(=| )' <<< "$line"; then exit 1; fi
            printf '%s\n' "$line" >> stellar_build_commands.txt
        done
        for marker in RAR_BIRTH_COMPOSITION_V1 RAR_STELLAR_COMMIT_V1 RAR_QUMOND_SSP_CLOCK_V1 RAR_EMPTY_PIC_GRAFIC_V1; do
            grep -aFq "$marker" "$exe"
        done ;;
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
if [[ "$build_mode" == --stellar ]]; then
    env -u LD_LIBRARY_PATH "$python" -B source/tests/prepare_qumond_cosmo_stellar.py "$root" \
        "$base/runs/rar_native_stellar_1279399" "${stellar_args[@]}"
    sha256sum ssp/* ic*/ic_* */effective.nml stellar_build_commands.txt executable_revision.txt "$exe" > inputs.sha256
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1 RAR_QUMOND_EVOLVE_DT=0.02
    export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
    for name in "${stellar_cases[@]}"; do
        path="$root/$name/effective.nml"
        echo "$path" >> effective_namelist_paths.txt
        grep -Eq "^ +feedback_mode='channel_resolved'," "$path"
        mond=.false.
        if [[ "$name" != newtonian ]]; then mond=.true.; fi
        external=0.,6d-9,0.
        if [[ "$name" == qumond_zero ]]; then external=0.,0.,0.; fi
        grep -Fxq " g_ext_mond=$external" "$path"
        for setting in "use_mond=$mond" cosmo=.true. pic=.true. hydro=.true. poisson=.true. use_fftw=.true. \
            nstepmax=4 nparttot=8192 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
            sink=.false. rt=.false. dust_mass_enabled=.false. metal=.true. cooling=.true. "cooling_method='original'" \
            eps_star=0.3 n_star=0.01 m_star=0.1 del_star=0. f_w=0. T2_star=0. \
            levelmin=3 levelmax=5 omega_b=0.0493017 omega_m=0.0493017 \
            "radiation_transport='none'" haardt_madau=.true. neq_chem=.false. \
            sf_birth_properties=.false. sf_virial=.false. ic_refmap_fixed=.true. abort_on_mg_nonconvergence=.true.; do
            grep -Fxq " $setting" "$path"
        done
    done
    cat output_policy.txt effective_namelist_paths.txt
    for name in "${stellar_cases[@]}"; do
        sha256sum -c --status inputs.sha256
        (cd "$name" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
        grep -Eq 'imetal[[:space:]]*=[[:space:]]*6([^0-9]|$)' "$name/run.log"
        grep -Eq 'ichem[[:space:]]*=[[:space:]]*7([^0-9]|$)' "$name/run.log"
        for slot in 00001 00002 00003 00006; do
            for level in 3 4 5; do
                grep -Fq "Reading file ../ic$level/ic_pvar_$slot" "$name/run.log"
            done
        done
        env -u LD_LIBRARY_PATH "$python" -B source/tests/check_qumond_cosmo_stellar.py \
            "$name" --model "$name" --steps 4 > "$name/summary.json"
    done
    sha256sum -c --status inputs.sha256
    env -u LD_LIBRARY_PATH "$python" -B source/tests/compare_qumond_cosmo_stellar.py "$root" 4 "${stellar_args[@]}" > paired_forces.json
    sha256sum paired_forces.json */summary.json */run.log */composite_*.tsv */gravity_kicks_*.tsv */particle*.tsv > results.sha256
    printf '%s\n' COSMO_STELLAR_TRANSACTIONS_VERIFIED > COMPLETE
    exit 0
fi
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
