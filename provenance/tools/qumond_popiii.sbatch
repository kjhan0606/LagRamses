#!/bin/bash
#SBATCH --job-name=rar-q-p3
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_popiii_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_popiii_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1752438
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_popiii.sbatch")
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
root=$base/runs/qumond_popiii_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cp "$0" job.sbatch
cp "$build"/{revisions.txt,ramses_final3d} .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256"|sha256sum -c --status
printf 'pilot=%s\npayload=%s\n' "$1" "$2" >> revisions.txt
mkdir source
git -C "$repo" archive "$1" provenance/tools/{paired_composite,rar_evolving_thermal,rar_native_particles}.py \
    tests/{qumond_thermal_clock,prepare_qumond_cosmo_stellar,check_qumond_cosmo_stellar,compare_qumond_cosmo_stellar,check_qumond_cosmo_step,check_grafic_zoom_reader}.py \
    tests/qumond_cosmo_step.nml.in provenance/results/rar_native_stellar_1279381/{effective.nml,inputs.sha256} |tar -x -C source
exe=$root/ramses_final3d
build_log=$build/make.log
python=/home/kjhan/miniconda3/bin/python
stellar_args=(--zero-field)
stellar_cases=(newtonian qumond qumond_zero)
build_mode=--stellar
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset RAR_COOLING_FRW_INTEGRAL RAR_COOLING_LEVEL_SUMMARY
clock_args=()
if [[ $# == 3 && $3 == --integrated ]]; then
    old=$base/runs/qumond_popiii_1752465
    (
        cd "$old"
        echo 'fedd36d7778e57e6ea6b0fc1e7d294e32124ec65909a5b4795a70afeaa16a18e  inputs.sha256' |sha256sum -c --status
        echo 'cd7e0e6b2da23ded96fe2067b358575b654d23f4e4a07dac6d70debd6a9cd9b8  results.sha256' |sha256sum -c --status
        sha256sum -c --status inputs.sha256
        sha256sum -c --status results.sha256
    )
    export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
    clock_args=(--integrated)
    echo 'integrated_reference=1752465' >> revisions.txt
elif [[ $# != 2 ]]; then exit 2; fi
cp "$build/revisions.txt" executable_revision.txt
printf 'z49 primordial stellar test, seven steps, three baryonic cases, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000\nzero dumps and backups, planned bytes=0 free_bytes=%s\n' "$free" > output_policy.txt
        for unit in lagRamses/{init_time.kjhan,star_formation.kjhan,stellar_ramses_runtime,qumond_composite_runtime} cuRamses/{umuscl.kjhan,cooling_fine.kjhan}; do
            line=$(grep -F -- "-c ../patch/$unit.f90 -o ${unit##*/}.o" "$build_log")
            [[ "$line" != *$'\n'* ]]
            for flag in -DNDIM=3 -DNPRE=8 -DNVAR=18 -DNENER=0 -DUSE_FFTW -DHDF5 -DRAR_POPIII -DPHASE0_STELLAR_ENRICHMENT; do
                [[ " $line " == *" $flag "* ]]
            done
            if grep -Eq -- ' -D(SNRT|DUST_LIVE|USE_CUDA)(=| )' <<< "$line"; then exit 1; fi
            printf '%s\n' "$line" >> stellar_build_commands.txt
        done
        for marker in RAR_POPIII_V1 RAR_BIRTH_COMPOSITION_V1 RAR_STELLAR_COMMIT_V1 RAR_QUMOND_SSP_CLOCK_V1 RAR_EMPTY_PIC_GRAFIC_V1; do
            grep -aFq "$marker" "$exe"
        done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1
unset RAR_QUMOND_STELLAR_SOURCES RAR_QUMOND_SINK_SOURCES RAR_QUMOND_COMPOSITE_CONTINUUM
unset RAR_QUMOND_EMPTY_PIC RAR_QUMOND_STELLAR_PIC RAR_NATIVE_PARTICLE_ROLE RAR_NATIVE_PARTICLE_CLOUD_WIDTH
unset RAR_GLOBAL_INVENTORY RAR_COOLING_COMMIT_LEDGER RAR_QUMOND_COMPOSITE_REGRID
if [[ "$build_mode" == --stellar ]]; then
    env -u LD_LIBRARY_PATH "$python" -B source/tests/prepare_qumond_cosmo_stellar.py "$root" \
        "$base/runs/rar_native_stellar_1279399" --primordial "${stellar_args[@]}"
    sha256sum ssp/* ic*/ic_* */effective.nml stellar_build_commands.txt executable_revision.txt "$exe" > inputs.sha256
    if ((${#clock_args[@]})); then
        cmp inputs.sha256 <(sed "s|$old/|$root/|g" "$old/inputs.sha256")
    fi
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1 RAR_QUMOND_EVOLVE_DT=0.1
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
            nstepmax=7 cooling_varmax=4. nparttot=8192 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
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
        grep -Fq RAR_POPIII_V1 "$name/run.log"
    done
    for name in "${stellar_cases[@]}"; do
        env -u LD_LIBRARY_PATH "$python" -B source/tests/check_qumond_cosmo_stellar.py \
            "$name" --model "$name" --steps 7 --primordial "${clock_args[@]}" > "$name/summary.json"
    done
    sha256sum -c --status inputs.sha256
    env -u LD_LIBRARY_PATH "$python" -B source/tests/compare_qumond_cosmo_stellar.py "$root" 7 "${stellar_args[@]}" > paired_forces.json
    sha256sum paired_forces.json */summary.json */run.log */composite_*.tsv */gravity_kicks_*.tsv */particle*.tsv > results.sha256
    if ((${#clock_args[@]})); then
        env -u LD_LIBRARY_PATH "$python" -B source/tests/qumond_thermal_clock.py "$old" "$root" > clock_contrast.json
        sha256sum clock_contrast.json >> results.sha256
    fi
    printf '%s\n' COSMO_STELLAR_TRANSACTIONS_VERIFIED > COMPLETE
    exit 0
fi
