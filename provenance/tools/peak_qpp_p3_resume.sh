#!/bin/bash
# Restore with the exact binary that produced each q_PP HDF5 file.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
stage=${stage:-resume}
extra=()
[[ $stage == resume || $stage == z84 || $stage == z71 ]]
marker="QPP_P3_${stage^^}_VERIFIED $model"
deck_model=$model
cap=0.0009
restart=1
old=00001
new=00002
target=160
root=$base/runs/peak_qpp_p3_${stage}_${model}_$SLURM_JOB_ID
parent_rev=e797299bb97274b509d4762aff420380249af955
case $model in
    q) ranks=16; id=1793174; build=1793072; step=9; check=peak_dual_resume; arg=--native-p3 ;;
    l) ranks=8; id=1793175; build=1791971; step=10; check=peak_qpp_restart; arg=p3 ;;
    *) exit 2 ;;
esac
output=1000000000
aout=1.1
budget=2147483648
policy="zero new dumps or backups"
if [[ $stage == z84 ]];then
    if [[ $model == q ]];then
        probe_id=1793285; step=161; output=160; check=peak_dual_segment
        budget=34359738368; policy="one step-160 checkpoint 12-16 GiB, no backup"
    else
        probe_id=1793286; step=200; aout=0.011699877790578905; arg=p3-160
        budget=42949672960; policy="one matched checkpoint 16-22 GiB, no backup"
    fi
fi
test "$SLURM_NTASKS" = "$ranks"
prior=$base/runs/peak_qpp_p3_epoch_${model}_$id
if [[ $stage == z71 ]];then
    restart=2;old=00002;new=00003;target=320
    parent_rev=155509fb6fec8b7b44132a34e6c0fb87b1c8ce6e
    if [[ $model == q ]];then
        id=1793478;step=321;output=320;check=peak_dual_segment
        budget=34359738368;policy="one step-320 checkpoint 12-16 GiB, no backup"
    else
        id=1793479;step=440;aout=0.01387312356273937;arg=p3-320
        budget=42949672960;policy="one matched checkpoint 16-22 GiB, no backup"
    fi
    prior=$base/runs/peak_qpp_p3_z84_${model}_$id
fi
if [[ $stage == z71 && $model == l && ${cadence:-standard} == half ]];then
    step=620
    cap=0.00045
    arg=p3-320-half
    deck_model=l_half
    marker="QPP_P3_Z71_HALF_VERIFIED l"
fi
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_${stage}_$model.sbatch")
cd "$root"
grep -Fxq "$SLURM_JOB_ID $rev $model" AUDITED
mkdir claimed
trap 'echo "Failure at $LINENO" > FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_resume.sh" >runner.sh
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_resume_deck.sh" >deck.sh
git -C "$repo" show "$rev:provenance/tools/$check.py" >audit.py
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_units.py" >units.py
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" >cooling.sh
free=$(df -B1 --output=avail .|tail -1)
(( free > budget ))
(cd "$prior"
 grep -Fxq "$parent_rev" revision.txt
 if [[ $stage == z71 ]];then
     grep -Fxq "QPP_P3_Z84_VERIFIED $model" COMPLETE
     cmp job.sbatch <(git -C "$repo" show "$parent_rev:provenance/tools/peak_qpp_p3_z84_${model}.sbatch")
     cmp runner.sh <(git -C "$repo" show "$parent_rev:provenance/tools/peak_qpp_p3_resume.sh")
 else
     grep -Fxq "QPP_P3_EPOCH_VERIFIED $model" COMPLETE
     cmp job.sbatch <(git -C "$repo" show "$parent_rev:provenance/tools/peak_qpp_p3_epoch_$model.sbatch")
     cmp runner.sh <(git -C "$repo" show "$parent_rev:provenance/tools/peak_qpp_early.sh")
 fi
 cmp site.json <(git -C "$repo" show "$rev:provenance/results/peak_qpp_zoom_1790373/summary.json")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
if [[ $stage == z71 ]];then
    git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_z71_deck.sh" > z71.sh
    cmp effective.nml <(bash z71.sh "$deck_model" <"$prior/effective.nml")
    if [[ $deck_model == l_half ]];then
        original=$base/runs/peak_qpp_p3_z71_l_1793735
        grep -Fq 'godunov+sync lev=' "$original/rank_0.log"
        cmp "$original/ramses_final3d" "$prior/ramses_final3d"
        cmp "$original/effective.nml" <(bash z71.sh l <"$prior/effective.nml")
        cmp effective.nml <(sed 's/  aexp_step_limit=0.0009$/  aexp_step_limit=0.00045/;s/  nstepmax=440$/  nstepmax=620/' "$original/effective.nml")
    fi
    cp "$prior/checkpoint_units.json" initial_units.json
elif [[ $stage == z84 ]];then
    probe=$base/runs/peak_qpp_p3_resume_${model}_$probe_id
    (cd "$probe"
     grep -Fxq "QPP_P3_RESUME_VERIFIED $model" COMPLETE
     grep -Fxq 9c7b16bfd99487560762a726718fb900d3dd2e18 revision.txt
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    cmp "$probe/ramses_final3d" "$prior/ramses_final3d"
    cmp "$probe/parent.json" "$prior/summary.json"
    cmp "$probe/effective.nml" <(bash deck.sh "$model" <"$prior/effective.nml")
    git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_z84_deck.sh" > z84.sh
    cmp effective.nml <(bash z84.sh "$model" <"$probe/effective.nml")
    cp "$probe/summary.json" resume.json
    cp "$probe/checkpoint_units.json" initial_units.json
else
    cmp effective.nml <(bash deck.sh "$model" <"$prior/effective.nml")
fi
if [[ $stage != resume ]];then
    git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_epoch.py" > stellar_check.py
    git -C "$repo" show "$rev:provenance/results/peak_qpp_identity_1791627/summary.json" > reference.json
    if [[ $model == q ]];then
        git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > peak_dual_series.py
        if [[ $stage == z71 ]];then
            cp "$prior/series.json" series.json
        else
            cp "$prior/summary.json" series.json
        fi
    else
        grep -Fxq "  match_aout=.true." effective.nml
        grep -Fxq "  aexp_step_limit=$cap" effective.nml
    fi
fi
sha256sum --strict --status -c staged.sha256
for key in nrestart=$restart nstepmax=$step noutput=1 aout=$aout tout=1.0d100 foutput=$output fbackup=1000000000 \
    levelmin=8 levelmax=22 rar_birth_level=22 rar_early_gas_refine=.true. rar_birth_cut=0.5 'nsubcycle=15*1' \
    'informat="hdf5"' abort_on_mg_nonconvergence=.true. use_fftw=.true. maxiter_fine=100 \
    hydro=.true. cosmo=.true. pic=.true. poisson=.true. cooling=.true. metal=.true. haardt_madau=.true. \
    agn=.true. sink=.true. sink_AGN=.true. smbh=.true. eps_star=0.01 rt=.false. dust_mass_enabled=.false.;do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
cp "$prior/summary.json" parent.json
cp "$prior"/{site.json,ramses_final3d} .
if [[ $stage != resume ]];then cp "$prior/stellar.json" initial_stellar.json;else cp "$prior/stellar.json" .;fi
git -C "$repo" show "$rev:provenance/results/peak_${model}mpi_build_${build}/${build}_artifacts.sha256" |
    sed -n 's|  source/bin/ramses_final3d$|  ramses_final3d|p' | sha256sum --strict --status -c -
mkdir "output_${old}"
for f in COMPLETE "data_${old}.h5" "info_${old}.txt";do
    test -s "$prior/output_${old}/$f"
    ln -s "$prior/output_${old}/$f" "output_${old}/$f"
done
for f in ic{8..14} ssp;do ln -s "$prior/$f" .;done
if [[ $model == q ]];then
    cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
    if [[ $stage == z71 ]];then
        cp "$prior/rank_0.log" parent.log
        extra+=(parent.log)
    else
        cp "$prior/rank_0.log" reference.log
        extra+=(reference.log)
    fi
fi
echo "q_PP $model restart through step $step $root/effective.nml noutput=1 aout=$aout tout=1e100 foutput=$output fbackup=1e9 $policy budget=$budget free=$free" >output_policy.txt
sha256sum job.sbatch *.sh revision.txt AUDITED staged.sha256 effective.nml output_policy.txt ramses_final3d \
    *.py *.json ssp/* "${extra[@]}" "$prior"/{artifacts,full}.sha256 > inputs.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_HDF5_PRESERVE_HILBERT=1
if [[ $model == q ]];then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_SECANT_GUESS=1
    export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
    export RAR_QUMOND_SEQUENTIAL_SEED=1
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000000476837158203125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000000476837158203125
else
    export RAR_COOLING_LEVEL_SUMMARY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
    export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
fi
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } >launcher.log 2>timing.txt
bash cooling.sh . "$ranks"
for f in rank_*.log;do
    if grep -Eaiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f";then exit 1;fi
done
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*)
if [[ $stage != resume ]];then
    test "${#outputs[@]}" = 2
    test -s output_${new}/COMPLETE
    test ! -L output_${new}
    test -s output_${new}/data_${new}.h5
    test ! -L output_${new}/data_${new}.h5
else
    test "${#outputs[@]}" = 1
fi
test "${#backups[@]}" = 0
test -L output_${old}/data_${old}.h5
unset LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
args=("$arg")
if [[ $stage == z71 && $model == q ]];then args=(continue --native-p3);fi
"$py" -sB audit.py "${args[@]}" > summary.json
if [[ $stage != resume ]];then
    "$py" -IsB units.py "$model" "$target" > checkpoint_units.json
    "$py" -IsB stellar_check.py "$model" "$target" > stellar.json
    "$py" -IsB - "$budget" "output_${new}" <<'PYTHON'
import json,sys
from pathlib import Path
a,b = [json.loads(Path(p+".json").read_text()) for p in ("initial_stellar","stellar")]
for key in ("shared_digest","primordial_digest","restart_policy","particles","sinks"):
    assert a[key] == b[key]
assert a["epoch"] < b["epoch"]
assert sum(f.stat().st_size for d in (".",sys.argv[2]) for f in Path(d).iterdir()
           if f.is_file() and not f.is_symlink()) < int(sys.argv[1])
PYTHON
    sha256sum rank_*.log "output_${new}"/{COMPLETE,info_${new}.txt,data_${new}.h5} > full.sha256
else
    "$py" -IsB units.py "$model" > checkpoint_units.json
fi
"$py" -IsB -c 'from pathlib import Path; assert sum(f.stat().st_size for f in Path(".").iterdir() if f.is_file()) < 2**31'
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
sha256sum rank_*.log > logs.sha256
sha256sum job.sbatch revision.txt *.sh AUDITED staged.sha256 effective.nml output_policy.txt inputs.sha256 timing.txt logs.sha256 *.json > artifacts.sha256
if [[ $stage != resume ]];then sha256sum full.sha256 >> artifacts.sha256;fi
echo "$marker" > COMPLETE
