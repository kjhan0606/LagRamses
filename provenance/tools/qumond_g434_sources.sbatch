#!/bin/bash
#SBATCH --job-name=rar-q-g434-sources
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_sources_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_sources_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=$1
mode=$2
use_mond=.true.
phase=${3:-compare}
checkpoint_job=${4:-}
continuation=${5:-standard}
fft_build=${6:-}
baseline_job=${7:-}
tracer_build=${8:-}
fft_regression=${9:-}
newton_output=false
write_restart_snapshot=true
newton_segments=()
target_scale=1.1
case "$continuation" in
    standard|profile) timestep=0.01; steps=1 ;;
    matched_full) timestep=0.085; steps=1 ;;
    matched_half) timestep=0.0425; steps=2 ;;
    adaptive_segment) timestep=0.085; steps=4 ;;
    adaptive_newton)
        timestep=0.085
        steps=4
        if (( $# > 10 )); then
            if (( $# == 13 )); then
                test "${13}" = --endpoint-snapshot
                newton_output=true
            else
                test "$#" -eq 12
            fi
            steps=24
            newton_segments=("${11}" "${12}")
        fi
        ;;
    adaptive_probe) timestep=0.17; steps=1; paired_control=${10:?Pass the two-step control job} ;;
    adaptive_target)
        if (( $# == 12 )); then
            test "${12}" = --newton
            use_mond=.false.
        else
            test "$#" -eq 11
        fi
        timestep=0.085
        steps=${10}
        target_scale=${11}
        [[ "$steps" =~ ^[1-9][0-9]{0,3}$ && "$target_scale" =~ ^0[.][0-9]+$ ]]
        ;;
    adaptive_resume)
        timestep=0.085
        steps=${10:-4}
        [[ "$steps" =~ ^[1-9][0-9]{0,3}$ ]]
        paired_epoch=${12:-}
        case "${11:-}" in
            --newton|--newton-pilot)
                test -z "$paired_epoch"
                use_mond=.false.
                if [[ "${11}" == --newton-pilot ]]; then
                    test "$steps" -eq 1
                    write_restart_snapshot=false
                fi
                ;;
        esac
        if [[ -n "$paired_epoch" ]]; then
            test "${11:-}" = 0.17
            test "$steps" -eq 8
            [[ "$paired_epoch" =~ ^[1-9][0-9]*$ ]]
            timestep=0.17
        fi
        ;;
    *) exit 2 ;;
esac
case "$continuation" in
    matched_*) test "$phase" = resume ;;
    profile) test "$phase" = resume; test -n "$fft_build" ;;
    adaptive_segment|adaptive_resume|adaptive_target|adaptive_probe|adaptive_newton)
        test "$phase" = adaptive; test -n "$fft_build" ;;
esac
if [[ -n "$fft_build" ]]; then
    [[ "$phase:$continuation" == resume:standard || "$phase:$continuation" == resume:profile || "$phase:$continuation" == adaptive:adaptive_* ]]
    [[ "$fft_build" =~ ^[1-9][0-9]*$ && "$baseline_job" =~ ^[1-9][0-9]*$ ]]
fi
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_g434_sources.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
python=/home/kjhan/miniconda3/bin/python
run_dir=$base/runs/qumond_g434_sources_$SLURM_JOB_ID
mkdir "$run_dir"
cd "$run_dir"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" archive "$revision" -- provenance/tools/qumond_g434_sources.py \
    tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py \
    provenance/tools/{qumond_zoom_tracer,lcdm_g434_metal_layout}.py | tar xf -
export PYTHONPATH="$PWD/tests"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
if [[ "$mode" == stage ]]; then
    test "$free" -gt 4294967296
    qumond=$base/initial_conditions/qumond_g434_zoom_ic_1763070
    lcdm=$base/runs/lcdm_g434_hllc_1762380
    reference=$base/runs/lcdm_g434_twelve_from_1752802/zoom
    first=$base/runs/qumond_g434_first_step_1763071
    (cd "$qumond"; grep -Fxq GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256)
    (cd "$first"; sha256sum --status -c inputs.sha256)
    awk '$2 ~ /^ic(8|9|10|11|12)\/ic_pvar_0000[123]$/ {print}' "$reference/matched.sha256" > primordial_reference.sha256
    test "$(wc -l < primordial_reference.sha256)" -eq 15
    (cd "$lcdm/full"; sha256sum --status -c "$run_dir/primordial_reference.sha256")
    sha256sum "$qumond/artifacts.sha256" "$first/inputs.sha256" "$lcdm/full/effective.nml" \
        "$reference/matched.sha256" > parents.sha256
    "$python" -B provenance/tools/qumond_g434_sources.py stage \
        "$qumond" "$lcdm" "$first/effective.nml" "$run_dir" > stage.json
    printf 'Registered Group 434 GRAFIC chemistry and audited startup inputs. No simulation steps or snapshots. New data budget 4 GiB, available bytes %s.\n' "$free" > output_policy.txt
    test "$(du -sb "$run_dir" | cut -f1)" -lt 4294967296
    sha256sum --status -c parents.sha256
    sha256sum job.sbatch revision.txt effective.nml stage.json parents.sha256 primordial_reference.sha256 \
        output_policy.txt ic*/ic_* ssp/* tests/*.py provenance/tools/*.py > artifacts.sha256
    echo G434_QUMOND_COUPLED_INPUTS_VERIFIED > COMPLETE
    exit 0
fi

[[ "$mode" =~ ^[1-9][0-9]*$ ]]
case "$phase" in
    compare|checkpoint|resume|adaptive) ;;
    *) exit 2 ;;
esac
budget=268435456
if [[ "$phase" == checkpoint ]]; then budget=25769803776; fi
if [[ "$phase" == adaptive ]]; then budget=1073741824; fi
if [[ "$continuation" == adaptive_segment ||
      ( "$continuation" == adaptive_resume && "$write_restart_snapshot" == true ) ||
      "$continuation" == adaptive_target || "$newton_output" == true ]]; then
    budget=25769803776
fi
test "$free" -gt "$budget"
stage=$base/runs/qumond_g434_sources_$mode
if [[ "$phase" == compare ]]; then
    verified=$base/runs/qumond_mpi_stellar_1763265
    (cd "$verified"; grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256 inherited_objects.sha256)
elif [[ "$phase" == adaptive ]]; then
    test "$tracer_build" = 1763964
    verified=$base/runs/rar_hilbert_restore_$tracer_build
    (cd "$verified"
     grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --status -c artifacts.sha256
     printf '%s  ramses_final3d\n' 3a847b47b53dcb4c667b7c365b48dd83bfee9c24adf7082ee22e88b8d21cdc27 | sha256sum --status -c)
else
    verified=$base/runs/rar_hilbert_restore_1763618
    (cd "$verified"
     grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --status -c artifacts.sha256
     printf '%s  ramses_final3d\n' b04d2f24d6640fe47a4517b4f8e1fe53ef428ac505ea2e601c8d5dd6de60c440 | sha256sum --status -c)
fi
(cd "$stage"; grep -Fxq G434_QUMOND_COUPLED_INPUTS_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256 parents.sha256)
for level in 8 9 10 11 12; do
    if [[ "$phase" == adaptive ]]; then
        mkdir "ic$level"
        for field in "$stage/ic$level"/ic_*; do ln -s "$field" "ic$level/"; done
    else
        ln -s "$stage/ic$level" "ic$level"
    fi
done
ln -s "$stage/ssp" ssp
cp "$verified/ramses_final3d" .
cmp ramses_final3d "$verified/ramses_final3d"
sha256sum "$stage/artifacts.sha256" "$verified/artifacts.sha256" "$verified/revision.txt" > parents.sha256
max_step=1
period=1000000000
new_output=00001
prior_output=
if [[ "$phase" == checkpoint ]]; then period=1; fi
if [[ "$continuation" == adaptive_segment ]]; then
    max_step=$steps
    period=$steps
elif [[ "$continuation" == adaptive_newton ]]; then
    max_step=$steps
    use_mond=.false.
    if [[ "$newton_output" == true ]]; then period=$steps; fi
fi
if [[ "$phase" == resume ]]; then
    [[ "$checkpoint_job" =~ ^[1-9][0-9]*$ ]]
    prior=$base/runs/qumond_g434_sources_$checkpoint_job
    (cd "$prior"
     grep -Fxq G434_QUMOND_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256 checkpoint.sha256)
    cmp ramses_final3d "$prior/ramses_final3d"
    mkdir output_00001
    for file in COMPLETE data_00001.h5; do ln -s "$prior/output_00001/$file" "output_00001/$file"; done
    sha256sum "$prior/artifacts.sha256" "$prior/checkpoint.sha256" >> parents.sha256
    max_step=$((1+steps))
fi
if [[ "$continuation" == adaptive_resume || "$continuation" == adaptive_target || "$continuation" == adaptive_probe ]]; then
    [[ "$checkpoint_job" =~ ^[1-9][0-9]*$ ]]
    prior=$base/runs/qumond_g434_sources_$checkpoint_job
    prior_marker=G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED
    if [[ "$use_mond" == .false. ]]; then prior_marker=G434_NEWTON_GRAVITY_CONTROL_VERIFIED; fi
    (cd "$prior"
     grep -Fxq "$prior_marker" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 checkpoint.sha256)
    prior_output=$(awk '$2 ~ /^output_[0-9]+\/data_[0-9]+[.]h5$/ {print substr($2,8,5)}' "$prior/checkpoint.sha256")
    [[ "$prior_output" =~ ^[0-9]{5}$ ]]
    printf -v new_output '%05d' "$((10#$prior_output+1))"
    mkdir "output_$prior_output"
    for file in COMPLETE "data_$prior_output.h5"; do
        ln -s "$prior/output_$prior_output/$file" "output_$prior_output/$file"
    done
    completed=$("$python" -B -c 'import json,sys; r=json.load(open(sys.argv[1])); print(r.get("final_coarse_step",r["completed_steps"]))' "$prior/summary.json")
    [[ "$completed" =~ ^[1-9][0-9]*$ ]]
    max_step=$((completed+steps))
    if [[ "$continuation" == adaptive_resume && "$write_restart_snapshot" == true ]]; then period=$max_step; fi
    if [[ "$continuation" == adaptive_target ]]; then
        "$python" -B -c 'import json,sys; a=json.load(open(sys.argv[1]))["final_scale_factor"]; assert a < float(sys.argv[2])' \
            "$prior/summary.json" "$target_scale"
    fi
    sha256sum "$prior/artifacts.sha256" "$prior/checkpoint.sha256" >> parents.sha256
fi
sed -e "s/^ nstepmax=1$/ nstepmax=$max_step/" -e "s/^ foutput=1000000000$/ foutput=$period/" \
    -e "s/^ aout=1.1$/ aout=$target_scale/" \
    "$stage/effective.nml" > effective.nml
if [[ "$use_mond" == .false. ]]; then
    sed -i 's/^ use_mond=.true.$/ use_mond=.false./' effective.nml
fi
if [[ "$phase" == resume ]]; then
    sed -i -e 's/^ nrestart=0$/ nrestart=1/' -e '/^ outformat=/a\ informat="hdf5"' effective.nml
fi
max_level=12
fixed_map=.true.
if [[ "$phase" == adaptive ]]; then
    max_level=13
    fixed_map=.false.
    # mass_sph is one mean L12 cell mass. Use eight mean cell masses at
    # each parent level as the first mass-only refinement threshold.
    sed -i -e 's/^ levelmax=12$/ levelmax=13/' -e 's/^ nsubcycle=5\*1$/ nsubcycle=6*1/' \
        -e 's/^ nexpand=5\*0$/ nexpand=6*0/' -e 's/^ ic_refmap_fixed=.true.$/ ic_refmap_fixed=.false./' \
        -e 's/^ m_refine=.*$/ m_refine=32768.,4096.,512.,64.,8.\n interpol_var=0\n interpol_type=0/' effective.nml
    grep -Fxq ' m_refine=32768.,4096.,512.,64.,8.' effective.nml
    grep -Fxq ' nsubcycle=6*1' effective.nml
    "$python" -B provenance/tools/qumond_zoom_tracer.py . 8 12
fi
if [[ -n "$prior_output" ]]; then
    sed -i -e "s/^ nrestart=0$/ nrestart=$((10#$prior_output))/" \
        -e '/^ outformat=/a\ informat="hdf5"' effective.nml
    grep -Fxq " nrestart=$((10#$prior_output))" effective.nml
    grep -Fxq ' informat="hdf5"' effective.nml
fi
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.true. rt=.false. \
    "radiation_transport='none'" levelmin=8 "levelmax=$max_level" ngridmax_auto=.false. npartmax_auto=.false. \
    "nstepmax=$max_step" noutput=1 "aout=$target_scale" tout=1.0d100 "foutput=$period" fbackup=1000000000 \
    "use_mond=$use_mond" use_fftw=.true. abort_on_mg_nonconvergence=.true. "ic_refmap_fixed=$fixed_map" \
    "riemann='hllc'" 'pressure_fix=.false.' cooling=.true. metal=.true. \
    "cooling_method='original'" dust_mass_enabled=.false. sink_AGN=.true. create_sinks=.true. "accretion_scheme='bondi'"; do
    grep -Fxq "$field" <(sed -e "s/^[[:blank:]]*//" -e "s/[[:blank:]]*$//" effective.nml)
done
test ! -e ic_sink
nodes=$SLURM_JOB_NUM_NODES
test "$SLURM_NTASKS" -eq 16
test "$nodes" -eq 1 || test "$nodes" -eq 2
ranks_per_node=$((SLURM_NTASKS / nodes))
if [[ "$nodes" == 2 && "$phase" == compare ]]; then
    reference=$base/runs/qumond_g434_sources_1763310
    (cd "$reference"; sha256sum --status -c inputs.sha256 parents.sha256)
    cmp effective.nml "$reference/effective.nml"
    cmp ramses_final3d "$reference/ramses_final3d"
    sha256sum "$reference/inputs.sha256" >> parents.sha256
fi
if [[ -n "$fft_build" ]]; then
    fft=$base/builds/qumond_g434_fft_$fft_build
    baseline=$base/runs/qumond_g434_sources_$baseline_job
    if [[ "$continuation" == adaptive_* ]]; then
        regression=$base/runs/rar_hilbert_restore_$fft_regression
        (cd "$regression"
         grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE
         sha256sum --status -c artifacts.sha256 build.log
         grep -Fxq "Use adaptive MPI FFT build $fft_build." storage.txt)
        cmp "$regression/ramses_final3d" "$fft/ramses_final3d"
        sha256sum "$regression/artifacts.sha256" >> parents.sha256
        fft_marker=G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED
        baseline_marker=G434_QUMOND_ADAPTIVE_FIRST_STEP_VERIFIED
        diff -u <(sed -E '/^[[:space:]]*(nstepmax|foutput|nrestart|informat|aout)=/d' "$baseline/effective.nml") \
            <(sed -E -e '/^[[:space:]]*(nstepmax|foutput|nrestart|informat|aout)=/d' \
                -e "s/^ use_mond=$use_mond$/ use_mond=.true./" effective.nml)
        for level in 8 9 10 11 12; do
            cmp "ic$level/ic_pvar_00013" "$baseline/ic$level/ic_pvar_00013"
        done
    else
        fft_marker=G434_MPI_FFT_RELINK_VERIFIED
        if [[ "$continuation" == profile ]]; then
            fft_marker=G434_MPI_FFT_PROFILE_RELINK_VERIFIED
        fi
        baseline_marker=G434_QUMOND_CHECKPOINT_RESUME_VERIFIED
        cmp effective.nml "$baseline/effective.nml"
    fi
    (cd "$fft"
     grep -Fxq "$fft_marker" COMPLETE
     sha256sum --status -c artifacts.sha256 parents.sha256 reference_objects.sha256)
    (cd "$baseline"
     grep -Fxq "$baseline_marker" COMPLETE
     sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
    cmp ramses_final3d "$baseline/ramses_final3d"
    cmp ramses_final3d "$fft/reference-final3d"
    sha256sum "$baseline/artifacts.sha256" "$fft/artifacts.sha256" >> parents.sha256
    cp "$fft/ramses_final3d" .
    if [[ -n "$prior_output" ]]; then
        cmp ramses_final3d "$prior/ramses_final3d"
        diff -u <(sed -E '/^[[:space:]]*(nstepmax|foutput|nrestart|informat|aout)=/d' "$prior/effective.nml") \
            <(sed -E '/^[[:space:]]*(nstepmax|foutput|nrestart|informat|aout)=/d' effective.nml)
    fi
fi
if [[ "$continuation" == adaptive_resume && -n "$paired_epoch" ]]; then
    epoch_control=$base/runs/qumond_g434_sources_$paired_epoch
    (cd "$epoch_control"
     grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256
     awk -v manifest="$prior/checkpoint.sha256" '$2==manifest {print}' parents.sha256 |
         sha256sum --strict --status -c -)
    cmp ramses_final3d "$epoch_control/ramses_final3d"
    diff -u <(sed -E '/^[[:space:]]*(nstepmax|foutput)=/d' "$epoch_control/effective.nml") \
        <(sed -E '/^[[:space:]]*(nstepmax|foutput)=/d' effective.nml)
    sha256sum "$epoch_control/artifacts.sha256" >> parents.sha256
fi
if [[ "$continuation" == adaptive_newton ]]; then
    paired_control=${10:?Pass the matching four-step QUMOND reference}
    [[ "$paired_control" =~ ^[1-9][0-9]*$ ]]
    control=$base/runs/qumond_g434_sources_$paired_control
    (cd "$control"
     grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
    cmp ramses_final3d "$control/ramses_final3d"
    printf 'requested_nodes=%s ranks_per_node=%s\n' "$nodes" "$ranks_per_node" | cmp - "$control/layout.txt"
    diff -u <(sed -e "s/^ foutput=4$/ foutput=$period/" \
        -e "s/^ nstepmax=4$/ nstepmax=$max_step/" "$control/effective.nml") \
        <(sed 's/^ use_mond=.false.$/ use_mond=.true./' effective.nml)
    cmp parents.sha256 "$control/parents.sha256"
    sha256sum "$control/artifacts.sha256" >> parents.sha256
    gravity_refs=("$control/summary.json")
    previous=$control
    for job in "${newton_segments[@]}"; do
        [[ "$job" =~ ^[1-9][0-9]*$ ]]
        segment=$base/runs/qumond_g434_sources_$job
        (cd "$segment"
         grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256
         awk -v manifest="$previous/checkpoint.sha256" '$2==manifest {print}' parents.sha256 |
             sha256sum --strict --status -c -)
        cmp ramses_final3d "$segment/ramses_final3d"
        cmp "$control/layout.txt" "$segment/layout.txt"
        diff -u <(sed -E '/^[[:space:]]*(nstepmax|foutput|nrestart|informat)=/d' "$control/effective.nml") \
            <(sed -E '/^[[:space:]]*(nstepmax|foutput|nrestart|informat)=/d' "$segment/effective.nml")
        sha256sum "$segment/artifacts.sha256" >> parents.sha256
        gravity_refs+=("$segment/summary.json")
        previous=$segment
    done
fi
printf 'requested_nodes=%s ranks_per_node=%s\n' "$nodes" "$ranks_per_node" > layout.txt
gravity_label=QUMOND
if [[ "$use_mond" == .false. ]]; then gravity_label='Newtonian baryon-only'; fi
printf 'Group 434 %s %s with 16 CPU ranks. Effective namelist %s/effective.nml. noutput=1, aout=%s, tout=1e100 and fbackup=1e9. nstepmax=%s, foutput=%s. No backups. File budget %s bytes, available bytes %s.\n' \
    "$gravity_label" "$phase" "$run_dir" "$target_scale" "$max_step" "$period" "$budget" "$free" > output_policy.txt
printf 'Step limit %s, synchronized timestep cap %s.\n' "$steps" "$timestep" >> output_policy.txt
if [[ "$continuation" == adaptive_newton ]]; then
    printf 'Newtonian baryon-only gravity control of QUMOND job %s.\n' "$paired_control" >> output_policy.txt
fi
if [[ "$continuation" == adaptive_resume && "$use_mond" == .false. ]]; then
    printf 'Newtonian baryon-only continuation from checkpoint job %s.\n' "$checkpoint_job" >> output_policy.txt
fi
if [[ -n "$fft_build" ]]; then
    printf 'Distributed MPI FFT from build %s. Matched replicated reference job %s.\n'         "$fft_build" "$baseline_job" >> output_policy.txt
fi
if [[ "$phase" == adaptive ]]; then
    printf 'Initial L8 through L12 level tracer plus gas mass cuts. L13 allowed.\n' >> output_policy.txt
fi
if [[ "$continuation" == adaptive_target ]]; then
    printf 'Write one HDF5 snapshot at the first completed step with aexp >= %s. Reference size 15.43 GB. Expected <=24 GiB.\n' \
        "$target_scale" >> output_policy.txt
elif [[ "$phase" == checkpoint || "$continuation" == adaptive_segment ||
      ( "$continuation" == adaptive_resume && "$write_restart_snapshot" == true ) ||
      "$newton_output" == true ]]; then
    printf 'Write one HDF5 checkpoint after %s steps. Reference size 15.43 GB. Expected <=24 GiB.\n' "$steps" >> output_policy.txt
    if [[ "$continuation" == adaptive_resume && -n "$paired_epoch" ]]; then
        printf 'Target reference aexp %s, z=94.521515545. Output only at the matched endpoint.\n' \
            "$("$python" -B -c 'import json,sys; print(json.load(open(sys.argv[1]))["final_scale_factor"])' \
                 "$epoch_control/summary.json")" >> output_policy.txt
    fi
    if [[ "$newton_output" == true ]]; then
        printf 'Newtonian matched endpoint aexp=%s only.\n' \
            "$("$python" -B -c 'import json,sys; print(json.load(open(sys.argv[1]))["final_scale_factor"])' \
                "${gravity_refs[-1]}")" >> output_policy.txt
    fi
else
    printf 'No new snapshots.\n' >> output_policy.txt
fi
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml parents.sha256 output_policy.txt layout.txt ramses_final3d > inputs.sha256
if [[ "$phase" == adaptive ]]; then
    sha256sum ic*/ic_pvar_00013 provenance/tools/{qumond_zoom_tracer,lcdm_g434_metal_layout}.py >> inputs.sha256
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
if [[ "$nodes" == 2 ]]; then export I_MPI_FABRICS=shm:ofi; fi
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT="$timestep" RAR_COOLING_FRW_INTEGRAL=1
if [[ -n "$fft_build" ]]; then export RAR_QUMOND_MPI_FFT=1; fi
if [[ "$continuation" == profile ]]; then export RAR_QUMOND_GMRES_PROFILE=1; fi
if [[ "$phase" == adaptive ]]; then
    export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$run_dir/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$run_dir/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --nodes="$nodes" --ntasks="$SLURM_NTASKS" --ntasks-per-node="$ranks_per_node" \
    --distribution=block:block --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
    bash -c 'printf "MPI rank %s on %s\n" "$SLURM_PROCID" "$(hostname -s)"; exec "$@"' _ \
    ./ramses_final3d effective.nml > launcher.log 2>&1; } 2> timing.txt
awk '/^MPI rank / {print $3, $5}' rank_*.log | sort -n > placement.txt
diff -u <(seq 0 "$((SLURM_NTASKS - 1))") <(cut -d ' ' -f 1 placement.txt)
test "$(awk '{print $2}' placement.txt | sort -u | wc -l)" -eq "$nodes"
awk '{count[$2]++} END {for (host in count) if (count[host] != expected) exit 1}' \
    expected="$ranks_per_node" placement.txt
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
if [[ -n "$prior_output" ]]; then
    test -L "output_$prior_output/data_$prior_output.h5"
    if [[ "$continuation" == adaptive_probe || "$write_restart_snapshot" == false ]]; then
        test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = "output_$prior_output"
    else
        test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n' | sort)" = \
            "$(printf '%s\n' "output_$prior_output" "output_$new_output")"
        test -f "output_$new_output/COMPLETE"
        test -s "output_$new_output/data_$new_output.h5"
    fi
elif [[ "$phase" == compare || "$phase:$continuation" == adaptive:standard ||
        ( "$continuation" == adaptive_newton && "$newton_output" == false ) ]]; then
    test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
else
    test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
    test -f output_00001/COMPLETE
    test -s output_00001/data_00001.h5
    if [[ "$phase" == resume ]]; then
        test -L output_00001/data_00001.h5
        test "$(readlink output_00001/data_00001.h5)" = "$prior/output_00001/data_00001.h5"
    fi
fi
test "$(du -sb "$run_dir" | cut -f1)" -lt "$budget"
git -C "$repo" show "$revision:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|ERROR:|NaN/Inf detected|Native composite .*failed' "$f"; then exit 1; fi
done
if [[ "$phase" == resume ]]; then
    "$python" -B provenance/tools/qumond_g434_sources.py audit rank_0.log \
        --resume-from "$prior/summary.json" --expected-steps "$steps" --timestep "$timestep" > summary.json
elif [[ "$phase" == adaptive ]]; then
    reference=()
    if [[ -n "$prior_output" ]]; then reference=(--resume-from "$prior/summary.json"); fi
    if [[ "$continuation" == adaptive_probe || "$continuation" == adaptive_newton ||
          ( "$continuation" == adaptive_resume && ( -n "$paired_epoch" || "$use_mond" == .false. ) ) ]]; then
        reference+=(--timestep "$timestep")
    fi
    if [[ "$continuation" == adaptive_target ]]; then
        reference+=(--target-scale-factor "$target_scale" --timestep-cap "$timestep")
    fi
    "$python" -B provenance/tools/qumond_g434_sources.py audit rank_0.log --adaptive \
        --expected-steps "$steps" "${reference[@]}" > summary.json
else
    "$python" -B provenance/tools/qumond_g434_sources.py audit rank_0.log > summary.json
fi
if [[ "$continuation" == adaptive_probe ]]; then
    [[ "$paired_control" =~ ^[1-9][0-9]*$ ]]
    control=$base/runs/qumond_g434_sources_$paired_control
    (cd "$control"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256
     grep -Fq "  $prior/checkpoint.sha256" parents.sha256)
    cmp ramses_final3d "$control/ramses_final3d"
    diff -u <(sed -E '/^[[:space:]]*(nstepmax|foutput)=/d' "$control/effective.nml") \
        <(sed -E '/^[[:space:]]*(nstepmax|foutput)=/d' effective.nml)
    "$python" -B provenance/tools/qumond_g434_sources.py compare-adaptive-probe \
        summary.json "$control/rank_0.log" "$prior/summary.json" > comparison.json
fi
if [[ "$use_mond" == .false. ]]; then
    grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+F[[:space:]]+0' rank_0.log
    if grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+T' rank_0.log; then exit 1; fi
    if [[ "$continuation" == adaptive_newton ]]; then
        "$python" -B provenance/tools/qumond_g434_sources.py compare-gravity \
            summary.json "${gravity_refs[@]}" > comparison.json
    fi
fi
if [[ "$continuation" == adaptive_resume && -n "$paired_epoch" ]]; then
    "$python" -B provenance/tools/qumond_g434_sources.py compare-adaptive-epoch \
        summary.json "$epoch_control/summary.json" > comparison.json
fi
if [[ "$continuation" == adaptive_target ]]; then
    env -u LD_LIBRARY_PATH "$python" -B - "output_$new_output/data_$new_output.h5" "$target_scale" <<'PYTHON'
import json
import sys

import h5py
import numpy as np

with open("summary.json") as stream:
    audit = json.load(stream)
with h5py.File(sys.argv[1]) as snapshot:
    header = snapshot["header"].attrs
    endpoint = header["aexp"].item()
    if endpoint < float(sys.argv[2]):
        raise ValueError("The HDF5 snapshot precedes the target scale factor")
    np.testing.assert_allclose(endpoint, audit["final_scale_factor"], atol=0, rtol=1e-12)
    np.testing.assert_equal(header["nstep_coarse"].item(), audit["final_coarse_step"])
PYTHON
fi
if [[ "$continuation" == profile ]]; then
    mpi_control=$base/runs/qumond_g434_sources_1763876
    (cd "$mpi_control"; sha256sum --strict --status -c artifacts.sha256)
    "$python" -B provenance/tools/qumond_g434_sources.py summarize-profile . "$mpi_control/summary.json" > profile.json
fi
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 summary.json launcher.log timing.txt placement.txt rank_*.log > artifacts.sha256
if [[ "$continuation" == profile ]]; then sha256sum profile.json >> artifacts.sha256; fi
if [[ -f comparison.json ]]; then sha256sum comparison.json >> artifacts.sha256; fi
case "$phase" in
    checkpoint)
        sha256sum output_00001/{COMPLETE,data_00001.h5} > checkpoint.sha256
        sha256sum checkpoint.sha256 >> artifacts.sha256
        echo G434_QUMOND_CHECKPOINT_VERIFIED > COMPLETE ;;
    resume) echo G434_QUMOND_CHECKPOINT_RESUME_VERIFIED > COMPLETE ;;
    compare) echo G434_QUMOND_COUPLED_FIRST_STEP_VERIFIED > COMPLETE ;;
    adaptive)
        if [[ "$write_restart_snapshot" == false ]]; then
            echo G434_NEWTON_RESTART_PREFLIGHT_VERIFIED > COMPLETE
        elif [[ "$continuation" == adaptive_segment || "$continuation" == adaptive_resume ||
                "$continuation" == adaptive_target ]]; then
            sha256sum "output_$new_output"/{COMPLETE,"data_$new_output.h5"} > checkpoint.sha256
            sha256sum checkpoint.sha256 >> artifacts.sha256
            if [[ "$use_mond" == .false. ]]; then
                echo G434_NEWTON_GRAVITY_CONTROL_VERIFIED > COMPLETE
            else
                echo G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED > COMPLETE
            fi
        elif [[ "$continuation" == adaptive_probe ]]; then
            echo G434_QUMOND_ADAPTIVE_TIMESTEP_VERIFIED > COMPLETE
        elif [[ "$continuation" == adaptive_newton ]]; then
            if [[ "$newton_output" == true ]]; then
                sha256sum output_00001/{COMPLETE,data_00001.h5} > checkpoint.sha256
                sha256sum checkpoint.sha256 >> artifacts.sha256
            fi
            echo G434_NEWTON_GRAVITY_CONTROL_VERIFIED > COMPLETE
        else
            echo G434_QUMOND_ADAPTIVE_FIRST_STEP_VERIFIED > COMPLETE
        fi ;;
esac
