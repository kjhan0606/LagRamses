#!/bin/bash
# Loaded by the q_PP one-step Slurm jobs from a pinned git object.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
fields=$base/initial_conditions/peak_qpp_fields_1790387
zoom=$base/initial_conditions/peak_qpp_zoom_1790373
build=$base/builds/astra_sequential_seed_build_1782859
lcdm=$base/runs/peak_pilot_l14_1775743_l
case ${2:-first} in
    first) variant=first;birth=14;width=0.0001220703125 ;;
    deep|p3) variant=$2;birth=22;width=0.000000476837158203125 ;;
    *) exit 2 ;;
esac
root=$base/runs/peak_qpp_${variant}_${model}_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_${variant}_$model.sbatch")
if [[ $variant == first ]];then
    mkdir "$root"
elif [[ $variant == p3 ]];then
    root=${3:?audited run directory}
    [[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_${model}_[A-Za-z0-9]+$ ]]
    test "$(realpath "$root")" = "$root"
    grep -Fxq "$rev $model" "$root/AUDITED"
    mkdir "$root/claimed"
    echo "$SLURM_JOB_ID" > "$root/claimed/jobid.txt"
else
    grep -Fxq "$SLURM_JOB_ID $rev $model" "$root/AUDITED"
    mkdir "$root/claimed"
fi
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_qpp_first.sh" > runner.sh
case "$model" in
    q) test "$SLURM_NTASKS" = 16
       donor=astra_peak_dual_reference_1781562
       deck=7e01ba1b586885d536ebda13a3a3584ff2d3944b0e2a6767f87d7f2fe0de975a
       expected=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f
       exe=$build/source/bin/ramses_final3d
       tags=(use_mond=.true. levelmax=14 rar_composite_birth=.true. nsubcycle=7*1)
       grep -Fxq SEQUENTIAL_CLOUD_L14_RESUME_VERIFIED "$base/runs/peak_sequential_cloud_resume_1790266/COMPLETE"
       if [[ $variant != p3 ]];then
           grep -Fxq DUAL_BIRTH_BUILD_VERIFIED "$build/COMPLETE"
           grep -Fxq c457998ace4241202918e62e8348244ed976f9fa "$build/revision.txt"
       fi ;;
    l) test "$SLURM_NTASKS" = 8
       donor=peak_ledger_run_1781289
       deck=cedf39dcd0193754577904993a17d631d4f422aab326124b366225d2e0bfbbd5
       expected=3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7
       exe=$lcdm/ramses_final3d
       tags=(use_mond=.false. levelmax=15 rar_adaptive_birth=.true. ivar_refine=18 nsubcycle=12*1 aexp_step_limit=2.22041998173770551e-04)
       grep -Fxq 'L14_FIRST_STEP_VERIFIED l' "$lcdm/COMPLETE" ;;
    *) exit 2 ;;
esac
git -C "$repo" show "$rev:provenance/results/$donor/effective.nml" | sed 's/slope_type=2$/slope_type=1/' > original.nml
echo "$deck  original.nml" | sha256sum --strict --status -c -
if [[ $variant == first ]];then
    mv original.nml effective.nml
else
    if [[ $model == q ]];then
        old=peak_qpp_first_q_1790427
        tags=(use_mond=.true. rar_composite_birth=.true. 'm_refine=2097152.,262144.,32768.,4096.,512.,64.,8*8.')
    else
        old=peak_qpp_first_l_1790426
        build=$base/builds/peak_morton_1776452
        expected=aaaaf4bcdf8b8a2e1abcd55cedfd40aea2b58daa2a9cbdac60ded2f285f85581
        exe=$build/source/bin/ramses_final3d
        if [[ $variant != p3 ]];then
            grep -Fxq WIDE_BUILD_VERIFIED "$build/COMPLETE"
            grep -Fxq e50c782e51da8ac00b5136493d57eae015caef33 "$build/revision.txt"
        fi
        tags=(use_mond=.false. rar_adaptive_birth=.true. ivar_refine=18 'm_refine=100*8.0d0' aexp_step_limit=2.22041998173770551e-04)
    fi
    tags+=(levelmax=22 'nsubcycle=15*1')
    git -C "$repo" show "$rev:provenance/results/$old/summary.json" >baseline.json
    git -C "$repo" show "$rev:provenance/tools/peak_qpp_deep_deck.sh" >deck.sh
    cmp original.nml <(git -C "$repo" show "$rev:provenance/results/$old/effective.nml")
    if [[ $variant == p3 ]];then
        cmp effective.nml <(bash deck.sh "$model" <original.nml | sed '/^ *rar_birth_level=22$/a\ rar_early_gas_refine=.true.')
        tags+=(rar_early_gas_refine=.true.)
        if [[ $model == q ]];then
            id=1793072
            options=(NVAR=19 QUMOND_CHEB8=1 RAR_POPIII_Q_MPI=1)
        else
            id=1791971
            options=(NVAR=18 RAR_POPIII_L_MPI=1)
        fi
        build=$base/builds/peak_morton_$id
        exe=$build/source/bin/ramses_final3d
        receipt=provenance/results/peak_${model}mpi_build_${id}/${id}
        cmp "$build/artifacts.sha256" <(git -C "$repo" show "$rev:${receipt}_artifacts.sha256")
        grep -Fxq WIDE_BUILD_VERIFIED "$build/COMPLETE"
        grep -Fxq 057190887c8c7136747de8c7921b309fee187268 "$build/revision.txt"
        for opt in RAR_POPIII=1 PHASE0_STELLAR_ENRICHMENT=1 HDF5=1 USE_FFTW=1 SNRT=0 USE_CUDA=0 "${options[@]}";do
            grep -Fxq "$opt" "$build/build_options.txt"
        done
        grep -Fxq 'e8c8a899a64f96af25f8a7d624a754f16f805d1244a1615b9a7fd1e4915ec641  source/patch/lagRamses/rar_popiii_data.inc' "$build/inputs.sha256"
        (cd "$build";sha256sum --strict --status -c inputs.sha256)
        expected=$(awk '$2=="source/bin/ramses_final3d" {print $1}' "$build/artifacts.sha256")
        cp "$build/artifacts.sha256" claimed/build.txt
    else
        cmp effective.nml <(bash deck.sh "$model" <original.nml)
    fi
    sha256sum --strict --status -c staged.sha256
    (cd "$build";sha256sum --strict --status -c artifacts.sha256)
    grep -Eq 'PASS +22 +1296' "$build/probe.txt"
    grep -Fq 'MORTON128=1' "$build/build_options.txt"
    cp "$build"/{revision.txt,build_options.txt,probe.txt} ./claimed/
fi
for key in nstepmax=1 nrestart=0 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    hydro=.true. pic=.true. cosmo=.true. poisson=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    maxiter_fine=100 levelmin=8 slope_type=1 pressure_fix=.false. jeans_ncells=0. rar_birth_level=$birth rar_birth_cut=0.5 \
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
echo "q_PP $model $variant z99 reader and one hydro step $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps or backups. budget=$budget free=$free" | tee output_policy.txt
(cd "$fields"
 grep -Fxq QPP_PAIRED_FIELDS_STAGED COMPLETE
 grep -Fxq 708ff817dad5d4eaebaab73fab028f43984bcfcd revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qpp_fields.sbatch")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
grep -Fxq PAIRED_QPP_L14_VERIFIED "$zoom/COMPLETE"
cmp "$fields/summary.json" "$zoom/summary.json"
cp "$fields/summary.json" site.json
cp "$fields"/{tag_mass,masks,clearance}.json .
cp "$fields/$model/registration.json" .
cp "$fields/l/matched.json" .
for lev in {8..14};do ln -s "$fields/$model/ic$lev" .;done
ln -s "$lcdm/ssp" .
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/inputs.sha256" | grep '  ssp/' | sha256sum --strict --status -c -
cp "$exe" ramses_final3d
echo "$expected  ramses_final3d" | sha256sum --strict --status -c -
for name in peak_qpp_start peak_dual_mask lcdm_g434_metal_layout lcdm_g434_metal_pair \
    lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_peak_base_tree g434_sink_tree_summary;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$f.py" > "$f.py"
done
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_qpp_start.py preflight "$model" > capacity.json
sha256sum job.sbatch revision.txt runner.sh effective.nml output_policy.txt ramses_final3d *.py *.json \
    ssp/* ic*/ic_* "$fields"/{artifacts,fields}.sha256 "$zoom/artifacts.sha256" > inputs.sha256
if [[ $variant != first ]];then
    cmp <(grep -E '  (ic[0-9]+/|ssp/)' inputs.sha256) <(git -C "$repo" show "$rev:provenance/results/$old/inputs.sha256" | grep -E '  (ic[0-9]+/|ssp/)')
    sha256sum original.nml deck.sh staged.sha256 AUDITED claimed/*.txt >>inputs.sha256
fi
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
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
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
if [[ $variant == p3 ]];then
    grep -Eq 'RAR_EARLY_GAS_REFINE up to level +22' "${logs[0]}"
fi
shopt -s nullglob
dumps=(output_[0-9]* backup_*)
test "${#dumps[@]}" = 0
for f in "${logs[@]}"; do
    test -f "$f"
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
unset LD_LIBRARY_PATH
check=check;mask=registered;tree=audit
if [[ $variant != first ]];then check=deep;mask=deep;tree=audit-deep;fi
if [[ $model == q ]];then
    "$py" -sB peak_dual_mask.py "$mask" qumond > summary.json
else
    grep -Eq 'Main step=[[:space:]]*1 ' run.log
    grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
    total=$("$py" -sB lcdm_peak_l13_gate.py "$tree")
    "$py" -sB g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
    mkdir base
    for f in base_tree_audit_rank*.txt;do ln -s "../$f" "base/${f/base_tree/sink_tree}";done
    "$py" -sB lcdm_peak_base_tree.py merged > base_summary.json
fi
"$py" -sB peak_qpp_start.py "$check" "$model" > checked.json
"$py" -IsB -c 'from pathlib import Path; assert sum(p.stat().st_size for p in Path(".").iterdir() if p.is_file()) < 8*1024**3'
sha256sum --strict --status -c inputs.sha256
sha256sum "${logs[@]}" *_tree_audit_rank*.txt > logs.sha256
sha256sum job.sbatch runner.sh revision.txt effective.nml output_policy.txt timing.txt inputs.sha256 logs.sha256 *.json > artifacts.sha256
if [[ $variant != first ]];then
    sha256sum original.nml deck.sh staged.sha256 AUDITED >>artifacts.sha256
    echo "QPP_${variant^^}_VERIFIED $model" > COMPLETE
else
    echo "QPP_STEP_VERIFIED $model" > COMPLETE
fi
