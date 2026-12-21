#!/bin/bash
#SBATCH --job-name=rar-g451-first
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_first_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_first_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
target=${3:-g451}
case "$target" in
 g451) stage_job=${4:-1801722} ;;
 g434|g470|g1059) stage_job=${4:?paired reader input job} ;;
 *) exit 2 ;;
esac
[[ $stage_job =~ ^[0-9]+$ ]]
phase=${5:-first}
case "$phase" in
 first) ;;
 force_ref|newton) test "$model" = q ;;
 epoch) [[ $target == g451 || $target == g470 ]] ;;
 *) exit 2 ;;
esac
staged=$base/initial_conditions/${target}_reader_inputs_$stage_job
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_first_step.sbatch)
case "$model" in
 l) donor=$base/runs/peak_qpp_p3_epoch_l_1793175; ranks=8; mem=32768; nml=lcdm.nml; exe=7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104 ;;
 q) donor=$base/runs/peak_qpp_p3_epoch_q_1793174; ranks=16; mem=20480; nml=qumond.nml; exe=4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9 ;;
 *) exit 2;;
esac
test "$SLURM_NTASKS" = "$ranks"
test "$SLURM_MEM_PER_CPU" = "$mem"
(cd "$staged"; grep -Fxq "${target^^}_PAIRED_READER_INPUTS_VERIFIED" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 grep "^.*  $model/ic" views.sha256|sha256sum --strict --status -c -
 cmp "$nml" "$model/effective.nml")
(cd "$donor"; grep -Fxq "QPP_P3_EPOCH_VERIFIED $model" COMPLETE; grep '  ssp/' inputs.sha256|sha256sum --strict --status -c -)
out=$base/runs/${target}_${phase}_${model}_$SLURM_JOB_ID
free=$(df -B1 --output=avail "$base"|tail -1)
((free > 4*1024**3))
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch; echo "$rev" > revision.txt
cp "$donor/ramses_final3d" .
echo "$exe  ramses_final3d"|sha256sum --strict --status -c -
cp "$staged"/{capacity.json,"$nml"} .
mv "$nml" effective.nml
ln -s "$donor/ssp" ssp
for level in {8..12}; do ln -s "$staged/$model/ic$level" .;done
for s in check_qumond_cosmo_step check_grafic_zoom_reader; do git -C "$repo" show "$rev:tests/$s.py" >"$s.py"; done
show tools/g451_first_audit.py >check.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
py=/home/kjhan/miniconda3/bin/python
clean_py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE "$py" -sB "$@"; }
if [[ $phase != epoch ]]; then
    if [[ $phase == newton ]]; then
        partner_id=${6:?verified QUMOND first step}
        [[ $partner_id =~ ^[0-9]+$ ]]
        partner=$base/runs/${target}_force_ref_q_$partner_id
        (cd "$partner"; grep -Fxq "${target^^}_FORCE_REFERENCE_VERIFIED q" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
        for level in {8..12}; do [[ ic$level -ef "$partner/ic$level" ]]; done
        [[ ssp -ef "$partner/ssp" ]]
        cmp ramses_final3d "$partner/ramses_final3d"
        cmp effective.nml "$partner/effective.nml"
        cmp <(sed -n '/^module purge/,/^srun/p' job.sbatch) <(sed -n '/^module purge/,/^srun/p' "$partner/job.sbatch")
        grep -Fxq ' use_mond=.true.' effective.nml
        sed -i 's/^ use_mond=\.true\.$/ use_mond=.false./' effective.nml
        show tools/zoom_gravity_control.py >zoom_gravity_control.py
    fi
    clean_py check.py "$model" "$donor" >control.json
    echo "${target^^} $model $phase reader and first hydro step at z=99. $out/effective.nml. nstepmax=1 noutput=1 aout=1.1 (unreachable) tout=1e100 foutput=fbackup=1e9. Zero dumps or backups; free bytes $free." >policy.txt
else
    baseline=$base/analysis/zoom_first_mass_1801833
    (cd "$baseline"; grep -Fxq ZOOM_TAGGED_GAS_MASS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    if [[ $target == g451 ]]; then
        budget=$base/analysis/zoom_first_mass_1801836
        (cd "$budget"; grep -Fxq ZOOM_TAGGED_GAS_MASS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
        cp "$budget/$model.json" initial.json
    else
        if [[ $model == q ]]; then
            first_id=${6:?verified QUMOND first hydro step}
        else
            first_id=${7:?verified LCDM first hydro step}
        fi
        [[ $first_id =~ ^[0-9]+$ ]]
        first=$base/runs/${target}_first_${model}_$first_id
        (cd "$first"; grep -Fxq "${target^^}_INITIAL_STEP_VERIFIED $model" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
        for level in {8..12}; do [[ ic$level -ef "$first/ic$level" ]]; done
        cmp effective.nml "$first/effective.nml"
        cmp ramses_final3d "$first/ramses_final3d"
        cp "$first/summary.json" initial.json
    fi
    cp "$baseline/$model.json" control.json
    show tools/zoom_epoch.py >zoom_epoch.py
    show tools/peak_qpp_p3_epoch.py >peak_qpp_p3_epoch.py
    options=()
    if [[ $model == l ]]; then
        partner_id=${6:?QUMOND checkpoint job}
        [[ $partner_id =~ ^[0-9]+$ ]]
        partner=$base/runs/${target}_epoch_q_$partner_id
        (cd "$partner"; grep -Fxq "${target^^}_EPOCH_VERIFIED q" COMPLETE; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        for level in {8..12}; do [[ "$partner/ic$level" -ef "$staged/q/ic$level" ]]; done
        cp "$partner/summary.json" partner.json
        options=(--partner partner.json)
    fi
    clean_py zoom_epoch.py prepare "$model" "$donor/output_00001/data_00001.h5" "${options[@]}" >policy.txt
fi
cat policy.txt
sha256sum job.sbatch revision.txt policy.txt effective.nml ramses_final3d *.json *.py ssp/* "$staged"/{artifacts,views}.sha256 >inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
if [[ $model == q ]]; then
 export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
 export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
 export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=1
 export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_MPI_FFT=1
 export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
 export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0000019073486328125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0000019073486328125
else
 export RAR_COOLING_LEVEL_SUMMARY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
 export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
fi
# Sequential sink insertion is available only with use_mond. Both arms of
# this short force comparison use the supported fresh-sink path instead.
if [[ $phase == force_ref || $phase == newton ]]; then unset RAR_QUMOND_SEQUENTIAL_SEED; fi
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
outputs=(output_[0-9]* backup_*); logs=(rank_*.log)
test "${#logs[@]}" = "$ranks"
if [[ $phase != epoch ]]; then
    test "${#outputs[@]}" = 0
else
    test "${#outputs[@]}" = 1
    test "${outputs[0]}" = output_00001
    test -s output_00001/COMPLETE
fi
for f in "${logs[@]}";do
 if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
if [[ $phase != epoch ]]; then
    audit_model=$model
    if [[ $phase == newton ]]; then audit_model=newton; fi
    clean_py check.py "$audit_model" >summary.json
    marker=INITIAL_STEP
    if [[ $phase == force_ref ]]; then marker=FORCE_REFERENCE; fi
    if [[ $phase == newton ]]; then
        clean_py zoom_gravity_control.py "$partner" "$out" >gravity.json
        marker=NEWTON_CONTROL
    fi
else
    grep -q 'Run completed' rank_0.log
    options=()
    if [[ $model == l ]]; then
        epoch=$(clean_py -c 'import json; print(json.load(open("partner.json"))["aexp"])')
        options=(--target "$epoch")
    fi
    clean_py zoom_epoch.py measure "$model" output_00001/data_00001.h5 --cap 20 "${options[@]}" >summary.json
    sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >checkpoint.sha256
    marker=EPOCH
fi
sha256sum rank_*.log >logs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 logs.sha256 policy.txt effective.nml control.json summary.json >artifacts.sha256
if [[ $phase == newton ]]; then sha256sum gravity.json >>artifacts.sha256; fi
if [[ $phase == epoch ]]; then sha256sum checkpoint.sha256 >>artifacts.sha256; fi
echo "${target^^}_${marker}_VERIFIED $model" >COMPLETE
