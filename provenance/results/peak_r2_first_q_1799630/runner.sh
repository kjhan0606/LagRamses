#!/bin/bash
# Loaded by the wide L11 one-step Slurm jobs from a pinned git object.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
fields=$base/initial_conditions/peak_r2_fields_1799585
zoom=$base/initial_conditions/peak_r2_zoom_1799475
build=$base/builds/astra_sequential_seed_build_1782859
lcdm=$base/runs/peak_pilot_l14_1775743_l
root=$2
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_first_${model}_[A-Za-z0-9]+$ ]]
test "$(realpath "$root")" = "$root"
grep -Fxq "$rev $model" "$root/AUDITED"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_r2_first_$model.sbatch")
cd "$root"
mkdir claimed
echo "$SLURM_JOB_ID" >jobid.txt
sha256sum --strict --status -c staged.sha256
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_r2_first.sh" > runner.sh
case "$model" in
    q) test "$SLURM_NTASKS" = 16
       donor=peak_qpp_first_q_1790427
       deck=7e01ba1b586885d536ebda13a3a3584ff2d3944b0e2a6767f87d7f2fe0de975a
       expected=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f
       exe=$build/source/bin/ramses_final3d
       tags=(use_mond=.true. levelmax=11 rar_composite_birth=.true. 'nsubcycle=4*1' 'm_refine=4096.,512.,64.')
       grep -Fxq SEQUENTIAL_CLOUD_L14_RESUME_VERIFIED "$base/runs/peak_sequential_cloud_resume_1790266/COMPLETE"
       grep -Fxq DUAL_BIRTH_BUILD_VERIFIED "$build/COMPLETE"
       grep -Fxq c457998ace4241202918e62e8348244ed976f9fa "$build/revision.txt" ;;
    l) test "$SLURM_NTASKS" = 8
       donor=peak_qpp_first_l_1790426
       deck=cedf39dcd0193754577904993a17d631d4f422aab326124b366225d2e0bfbbd5
       expected=3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7
       exe=$lcdm/ramses_final3d
       tags=(use_mond=.false. levelmax=12 rar_adaptive_birth=.true. ivar_refine=18 'nsubcycle=5*1' aexp_step_limit=2.22041998173770551e-04)
       grep -Fxq 'L14_FIRST_STEP_VERIFIED l' "$lcdm/COMPLETE" ;;
    *) exit 2 ;;
esac
cmp donor.nml <(git -C "$repo" show "$rev:provenance/results/$donor/effective.nml")
echo "$deck  donor.nml" |sha256sum --strict --status -c -
cmp deck.py <(git -C "$repo" show "$rev:provenance/tools/peak_r2_deck.py")
/home/kjhan/miniconda3/bin/python -IsB deck.py verify "$model"
for key in nstepmax=1 nrestart=0 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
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
budget=$((8*1024**3))
((free > 2*budget))
echo "R2 $model z99 reader and one hydro step $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps or backups. budget=$budget free=$free" | tee output_policy.txt
(cd "$fields"
 grep -Fxq R2_GRAFIC_STAGED COMPLETE
 grep -Fxq 1c29b19f71b0cc9ecb43097c0560a6eb60726ed8 revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_r2_fields.sbatch")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
cmp "$fields/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_r2_fields_1799585/artifacts.sha256")
cmp "$zoom/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_r2_zoom_1799475/artifacts.sha256")
cp "$fields/summary.json" fields.json
cp "$fields/coverage.json" .
git -C "$repo" show "$rev:provenance/results/peak_r2_capacity_1799602/summary.json" >forecast.json
cp "$fields/$model/registration.json" .
cp "$fields/l/matched.json" .
for lev in {8..11};do ln -s "$fields/$model/ic$lev" .;done
ln -s "$lcdm/ssp" .
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/inputs.sha256" | grep '  ssp/' | sha256sum --strict --status -c -
cp "$exe" ramses_final3d
echo "$expected  ramses_final3d" | sha256sum --strict --status -c -
for name in peak_r2_audit peak_dual_mask lcdm_g434_metal_layout lcdm_g434_metal_pair \
    lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_peak_base_tree g434_sink_tree_summary;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$f.py" > "$f.py"
done
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_r2_audit.py pre "$model" > masks.json
sha256sum job.sbatch revision.txt runner.sh jobid.txt staged.sha256 AUDITED donor.nml effective.nml output_policy.txt ramses_final3d *.py *.json \
    ssp/* ic*/ic_* "$fields"/{artifacts,fields}.sha256 "$zoom/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
mpi=(srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1)
TIMEFORMAT='elapsed_seconds=%R'
if [[ $model == q ]]; then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=1
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_QUMOND_MPI_FFT=1
    export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0009765625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0009765625
    { time "${mpi[@]}" --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
    git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
    logs=(rank_*.log)
else
    export RAR_COOLING_LEVEL_SUMMARY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
    export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
    { time "${mpi[@]}" ./ramses_final3d effective.nml </dev/null > run.log 2>&1; } 2> timing.txt
    logs=(run.log)
fi
shopt -s nullglob
dumps=(output_[0-9]* backup_*)
test "${#dumps[@]}" = 0
for f in "${logs[@]}"; do
    test -f "$f"
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
unset LD_LIBRARY_PATH
if [[ $model == q ]];then
    "$py" -sB peak_dual_mask.py wide qumond > summary.json
else
    grep -Eq 'Main step=[[:space:]]*1 ' run.log
    grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
    total=$("$py" -sB lcdm_peak_l13_gate.py audit)
    "$py" -sB g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
    mkdir base
    for f in base_tree_audit_rank*.txt;do ln -s "../$f" "base/${f/base_tree/sink_tree}";done
    "$py" -sB lcdm_peak_base_tree.py merged > base_summary.json
fi
"$py" -sB peak_r2_audit.py post "$model" > checked.json
"$py" -IsB -c 'from pathlib import Path; assert sum(p.stat().st_size for p in Path(".").iterdir() if p.is_file()) < 8*1024**3'
sha256sum --strict --status -c inputs.sha256
sha256sum "${logs[@]}" *_tree_audit_rank*.txt > logs.sha256
sha256sum job.sbatch runner.sh revision.txt jobid.txt staged.sha256 donor.nml AUDITED effective.nml output_policy.txt timing.txt inputs.sha256 logs.sha256 *.json > artifacts.sha256
echo "R2_STEP_VERIFIED $model" > COMPLETE
