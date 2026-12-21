#!/bin/bash
# Matched epoch previously reached by the compact pilot. Keep both inputs independent.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
root=$2
target=0.01007596192292711
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_${model}_[A-Za-z0-9]{8}$ ]]
test "$(realpath "$root")" = "$root"
grep -Fxq "$rev $model" "$root/AUDITED"
cmp "$0" <(show tools/peak_r2_early_$model.sbatch)
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
echo "$SLURM_JOB_ID" >jobid.txt
sha256sum --strict --status -c staged.sha256
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/peak_r2_early.sh >runner.sh
source_model=$model
case "$model" in
q|n) first=/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_first_q_rAVryROG
   source_model=q
   id=1799630
   mond=.true.
   if [[ $model == n ]];then mond=.false.;fi
   test "$SLURM_NTASKS" = 16
   tags=(nstepmax=9 foutput=8 aout=1.1 use_mond=$mond levelmax=11 'm_refine=4096.,512.,64.' 'nsubcycle=4*1')
   policy="model=$model dt=0.0425 nstepmax=9 foutput=8 aout=1.1 checkpoint at step 8 about 5-7 GiB" ;;
l) first=/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_first_l_z563P2xL
   id=1799631
   test "$SLURM_NTASKS" = 8
   tags=(nstepmax=16 foutput=1000000000 aout=$target match_aout=.true. aexp_step_limit=0.0009 use_mond=.false. levelmax=12 'nsubcycle=5*1')
   policy="LCDM nstepmax=16 foutput=1e9 aout=$target match_aout=T about 7-10 GiB" ;;
*) exit 2;;
esac
(cd "$first"
 test ! -e FAILED
 grep -Fxq "R2_STEP_VERIFIED $source_model" COMPLETE
 grep -Fxq "$id" jobid.txt
 grep -Fxq f360919b1396f3574a8d8e84d19f6724a8f9b7ab revision.txt
 cmp artifacts.sha256 <(show results/peak_r2_first_${source_model}_$id/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
cmp original.nml "$first/effective.nml"
cmp deck.sh <(show tools/peak_r2_early_deck.sh)
bash deck.sh "$model" <original.nml |cmp - effective.nml
for key in nrestart=0 noutput=1 tout=1.0d100 fbackup=1000000000 \
    hydro=.true. pic=.true. cosmo=.true. poisson=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    maxiter_fine=100 levelmin=8 slope_type=1 pressure_fix=.false. jeans_ncells=0. rar_birth_level=11 rar_birth_cut=0.5 \
    metal=.true. cooling=.true. haardt_madau=.true. eps_star=0.01 n_star=1.0 sink=.true. sink_AGN=.true. \
    agn=.true. smbh=.true. bondi=.true. create_sinks=.true. agn_coarse_dump=.false. Mseed=1.d5 nsinkmax=8 \
    rt=.false. "radiation_transport='none'" dust_mass_enabled=.false. "${tags[@]}";do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
grep -Fq "feedback_mode='channel_resolved'" effective.nml
grep -Fq 'use_snii=.true.,use_snia=.true.' effective.nml
free=$(df -B1 --output=avail .|tail -1)
budget=$((20*1024**3))
((free>2*budget))
echo "$root/effective.nml z99 L11 short evolution. noutput=1 tout=1e100 fbackup=1e9 one dump no backups $policy budget=$budget free=$free" >output_policy.txt
ln -s "$first"/{ic8,ic9,ic10,ic11,ssp} .
cp "$first"/{ramses_final3d,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
cp "$first/artifacts.sha256" first.sha256
extra=()
if [[ $model == q ]];then
    cp "$first/summary.json" baseline.json
    cp "$base/runs/peak_dual_series_1782177/parent.log" .
    show results/peak_dual_series_1782177/inputs.sha256 | grep '  parent.log$' |sha256sum --strict --status -c -
    show tools/peak_dual_series.py >audit.py
    extra=(parent.log)
elif [[ $model == n ]];then
    partner=/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_q_F4oFS9K6
    (cd "$partner"
     test ! -e FAILED
     grep -Fxq "R2_EARLY_VERIFIED q" COMPLETE
     grep -Fxq 1799678 jobid.txt
     cmp artifacts.sha256 <(show results/peak_r2_early_q_1799678/artifacts.sha256)
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
    cmp "$partner/ramses_final3d" ramses_final3d
    sed 's/^ use_mond=\.true\.$/ use_mond=.false./' "$partner/effective.nml" | cmp - effective.nml
    for item in ic{8..11} ssp;do test "$partner/$item" -ef "$item";done
    cp "$partner/baseline.json" .
    cp "$partner/summary.json" qumond.json
    show tools/peak_dual_newton.py >audit.py
    show tools/peak_dual_series.py >peak_dual_series.py
    extra=("$partner"/{artifacts,full}.sha256)
else
    cp "$first/summary.json" first_step.json
    for name in peak_zoom_lepoch peak_eint_gate lcdm_g434_metal_pair; do show "tools/$name.py" >"$name.py"; done
fi
sha256sum job.sbatch runner.sh revision.txt jobid.txt staged.sha256 deck.sh original.nml first.sha256 AUDITED effective.nml output_policy.txt ramses_final3d *.py *.json ic*/ic_* ssp/* "${extra[@]}" >inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1 RAR_COOLING_LEVEL_SUMMARY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
mpi=(srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1)
TIMEFORMAT='elapsed_seconds=%R'
if [[ $source_model == q ]]; then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1
    # Sequential seeding requires use_mond. Both audits require zero births and sinks.
    if [[ $model == n ]];then
        export RAR_QUMOND_SEQUENTIAL_SEED=0
    else
        export RAR_QUMOND_SEQUENTIAL_SEED=1
    fi
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_MPI_FFT=1
    export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0009765625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0009765625
    { time "${mpi[@]}" --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
    git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
    logs=(rank_*.log)
else
    export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
    export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
    { time "${mpi[@]}" --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
    logs=(rank_*.log)
fi
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*)
test "${#outputs[@]}" = 1
test "${outputs[0]}" = output_00001
test "${#backups[@]}" = 0
test "${#logs[@]}" = "$SLURM_NTASKS"
test -f output_00001/COMPLETE
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq '[RAR_FRW_CLOCK]' rank_0.log
grep -Fq '[RAR_COOLING_LEVEL]' rank_0.log
for f in "${logs[@]}"; do
    test -f "$f"
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
unset LD_LIBRARY_PATH
if [[ $model == q ]];then
    "$py" -sB -c 'import audit; audit.main(127,11)' >summary.json
    "$py" -IsB -c 'import json,math; assert math.isclose(json.load(open("summary.json"))["aexp"][7],.01007596192292711,rel_tol=1.e-11)'
elif [[ $model == n ]];then
    grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+F[[:space:]]+0' rank_0.log
    "$py" -sB audit.py 11 >summary.json
else
    "$py" -sB peak_zoom_lepoch.py "$target" >summary.json
fi
"$py" -IsB -c 'from pathlib import Path; assert sum(p.stat().st_size for d in (".","output_00001") for p in Path(d).iterdir() if p.is_file()) < 20*1024**3'
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > full.sha256
sha256sum job.sbatch runner.sh revision.txt jobid.txt staged.sha256 deck.sh original.nml first.sha256 AUDITED effective.nml output_policy.txt timing.txt inputs.sha256 full.sha256 *.json >artifacts.sha256
echo "R2_EARLY_VERIFIED $model" >COMPLETE
