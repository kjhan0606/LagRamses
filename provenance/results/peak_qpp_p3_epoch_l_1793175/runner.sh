#!/bin/bash
# Matched early checkpoint at the second site. Source only from the pinned wrapper.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
profile=early
width=0.0001220703125
birth=14
if [[ ${2:-} == p3 ]];then
    profile=p3_epoch
    birth=22
    width=0.000000476837158203125
fi
root=$base/runs/peak_qpp_${profile}_${model}_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_${profile}_$model.sbatch")
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/peak_qpp_early.sh" > runner.sh
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
target=0.01007596192292711
q=$base/runs/peak_qpp_first_q_1790427
l=$base/runs/peak_qpp_first_l_1790426
if [[ $profile == p3_epoch ]];then
    q=/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_q_Eflk1yDJ
    l=/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_l_oL93S4Ah
    git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_epoch.py" > stellar_check.py
    git -C "$repo" show "$rev:provenance/results/peak_qpp_identity_1791627/summary.json" > reference.json
fi
for b in q l;do
    (cd "${!b}"
     if [[ $profile == p3_epoch ]];then
         grep -Fxq "QPP_P3_VERIFIED $b" COMPLETE
         grep -Fxq 8c6ef8f43820e62557c2f5c786e91bb8e7098492 revision.txt
         if [[ $b == q ]];then id=1793128;else id=1793127;fi
         grep -Fxq "$id" claimed/jobid.txt
         sha256sum --strict --status -c inputs.sha256
     else
         grep -Fxq "QPP_STEP_VERIFIED $b" COMPLETE
         grep -Fxq 4c9a4054f681c1cd45d8e741ee0e6869df3c70e0 revision.txt
     fi
     sha256sum --strict --status -c artifacts.sha256 logs.sha256)
    cp "${!b}/checked.json" "$b.json"
done
cmp "$q/site.json" "$l/site.json"
cp "$q/site.json" site.json
"$py" -IsB - <<'PY'
import json,math
q,l=[json.load(open(b+".json")) for b in "ql"]
assert (q["model"],l["model"])==("q","l") and q["site"]==l["site"]=="q_PP"
assert all(math.isclose(t["aexp"],.01000222816632185,rel_tol=1.e-12) and abs(t["tag_error"])<1.e-5 for t in (q,l))
assert math.isclose(l["aexp"],q["aexp"],rel_tol=1.e-12)
PY
free=$(df -B1 --output=avail .|tail -1)
case "$model" in
    q) test "$SLURM_NTASKS" = 16
       budget=$((32*1024**3))
       prior=$q
       deck=3a9fe0ac97d05c50fe6896d6b8278fbad14bedbcb88e2134c8ec53efc158d9eb
       exe=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f
       cp "$q"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
       cp "$q/summary.json" baseline.json
       cp "$base/runs/peak_dual_series_1782177/parent.log" .
       git -C "$repo" show "$rev:provenance/results/peak_dual_series_1782177/inputs.sha256" | grep '  parent.log$' | sha256sum --strict --status -c -
       git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > audit.py
       extra=(parent.log)
       policy="nstepmax=9 aout=1.1 foutput=8 one step-8 checkpoint 12-16 GiB"
       sed 's/^ nstepmax=1$/ nstepmax=9/;s/^ foutput=1000000000$/ foutput=8/' "$q/effective.nml" | cmp - effective.nml ;;
    n) test "$SLURM_NTASKS" = 16
       budget=$((32*1024**3))
       prior=$q
       partner=$base/runs/peak_qpp_early_q_1790529
       (cd "$partner";grep -Fxq 'QPP_EARLY_VERIFIED q' COMPLETE
        grep -Fxq 5a141a311a4a8621474941bea49ddac3d6a94ed8 revision.txt
        sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
       cmp site.json "$partner/site.json"
       cmp "$partner/ramses_final3d" "$prior/ramses_final3d"
       for item in ic{8..14} ssp;do test "$partner/$item" -ef "$prior/$item";done
       deck=14e968e6c9c16be4bed78d15bcb8ef41069b3f0fc94cca638d9beb0dbe2559d2
       exe=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f
       sed 's/^ use_mond=\.true\.$/ use_mond=.false./' "$partner/effective.nml" | cmp - effective.nml
       cp "$partner"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,baseline.json} .
       cp "$partner/summary.json" qumond.json
       git -C "$repo" show "$rev:provenance/tools/peak_dual_newton.py" > audit.py
       git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > peak_dual_series.py
       extra=("$partner"/{artifacts,full}.sha256)
       policy="Newtonian baryon control nstepmax=9 aout=1.1 foutput=8 one step-8 checkpoint 12-16 GiB" ;;
    l) test "$SLURM_NTASKS" = 8
       budget=$((40*1024**3))
       prior=$l
       deck=b7dd016eea66f0c0ce2f73b5267b264b3ea97aad75260deab3ae6d16293ce9d6
       exe=3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7
       partner_id=$2
       if [[ $profile == p3_epoch ]];then partner_id=$3;fi
       [[ $partner_id =~ ^[0-9]+$ ]]
       partner=$base/runs/peak_qpp_${profile}_q_$partner_id
       (cd "$partner";grep -Fxq "QPP_${profile^^}_VERIFIED q" COMPLETE
        grep -Fxq "$rev" revision.txt
        sha256sum --strict --status -c artifacts.sha256 full.sha256)
       cmp site.json "$partner/site.json"
       "$py" -IsB - "$partner" "$target" <<'PY'
import sys,math,json,h5py
from pathlib import Path
root=Path(sys.argv[1])
report=json.loads((root/"summary.json").read_text())
with h5py.File(root/"output_00001/data_00001.h5") as f:
    h=f["header"].attrs
    assert h["nstep_coarse"].item()==h["qumond_source_generation"].item()==report["checkpoint_step"]==8
    assert h["qumond_source_mode"].item()==127
    for epoch in (report["aexp"][7],h["aexp"].item()):
        assert math.isclose(epoch,float(sys.argv[2]),rel_tol=1.e-11)
PY
       cp "$l/summary.json" first_step.json
       for name in peak_zoom_lepoch peak_eint_gate lcdm_g434_metal_pair;do
           git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
       done
       extra=("$partner"/{artifacts,full}.sha256)
       policy="nstepmax=16 aout=$target match_aout=T foutput=1e9 one matched snapshot 16-22 GiB"
       sed -e 's/^  nstepmax=1$/  nstepmax=16/' -e 's/^  aexp_step_limit=.*/  aexp_step_limit=0.0009/' \
           -e "s/^  aout=1.1$/  match_aout=.true.\\n  aout=$target/" "$l/effective.nml" | cmp - effective.nml ;;
    *) exit 1 ;;
esac
((free > budget))
if [[ $profile == p3_epoch ]];then
    case "$model" in
        q) exe=4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9;deck=aa5e174659133e93bb36f723d24e27536316abfb6b2540812f32b677763ee88f ;;
        l) exe=7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104;deck=36425cf81131322742b4fcc591442658d66facfeda98fc7f958fef8bb9e4e39c ;;
        *) exit 2 ;;
    esac
else
    (cd "$prior";sha256sum --strict --status -c inputs.sha256)
fi
cp "$prior/ramses_final3d" .
printf '%s  effective.nml\n%s  ramses_final3d\n' "$deck" "$exe" | sha256sum --strict --status -c -
for name in ic{8..14} ssp;do ln -s "$prior/$name" .;done
echo "q_PP $model $root/effective.nml noutput=1 tout=1e100 fbackup=1e9 no backups $policy budget=$budget free=$free" > output_policy.txt
if [[ $profile == p3_epoch && $model == l ]];then
    cp "$partner/stellar.json" partner.json
fi
sha256sum job.sbatch runner.sh revision.txt effective.nml output_policy.txt ramses_final3d *.py *.json \
    ssp/* ic*/ic_* "$prior/inputs.sha256" "$q/artifacts.sha256" "$l/artifacts.sha256" "${extra[@]}" > inputs.sha256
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
if [[ $model == q || $model == n ]]; then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1
    # poisson_commons requires use_mond for sequential seeding. Both
    # audits reject any birth or sink activity in this early comparison.
    if [[ $model == n ]];then
        export RAR_QUMOND_SEQUENTIAL_SEED=0
    else
        export RAR_QUMOND_SEQUENTIAL_SEED=1
    fi
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_MPI_FFT=1
    export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
    { time "${mpi[@]}" --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
    git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
else
    export RAR_COOLING_LEVEL_SUMMARY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
    export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
    { time "${mpi[@]}" --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
fi
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*) logs=(rank_*.log)
test "${#outputs[@]}" = 1
test "${outputs[0]}" = output_00001
test "${#backups[@]}" = 0
test "${#logs[@]}" = "$SLURM_NTASKS"
test -f output_00001/COMPLETE
for f in "${logs[@]}";do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
unset LD_LIBRARY_PATH
if [[ $model == q || $model == n ]]; then
    if [[ $model == q ]];then
        "$py" -sB -c 'import audit,sys; audit.main(127,int(sys.argv[1]))' "$birth" > summary.json
    else
        "$py" -sB audit.py > summary.json
        grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+F[[:space:]]+0' rank_0.log
        grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
    fi
    "$py" -IsB - "$target" <<'PY'
import json,math,sys
assert math.isclose(json.load(open("summary.json"))["aexp"][7],float(sys.argv[1]),rel_tol=1.e-11)
PY
else
    "$py" -sB peak_zoom_lepoch.py "$target" > summary.json
fi
if [[ $profile == p3_epoch ]];then
    grep -Eq 'RAR_EARLY_GAS_REFINE up to level +22' rank_0.log
    "$py" -IsB stellar_check.py "$model" > stellar.json
fi
"$py" -IsB - "$budget" <<'PY'
from pathlib import Path
import sys
assert sum(f.stat().st_size for d in (".","output_00001") for f in Path(d).iterdir()
           if not f.is_symlink() and f.is_file()) < int(sys.argv[1])
PY
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > full.sha256
sha256sum job.sbatch runner.sh revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 *.json > artifacts.sha256
echo "QPP_${profile^^}_VERIFIED $model" > COMPLETE
