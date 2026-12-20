#!/bin/bash
#SBATCH --job-name=rar-l14-cal-segment
#SBATCH --partition=normal
#SBATCH --no-requeue
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=22:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_lsegment_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_lsegment_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_calibrated_lsegment.sbatch")
root=$base/runs/peak_calibrated_lsegment_$SLURM_JOB_ID
prior=$base/runs/peak_pilot_l14_1775743_l
calibrated=$base/runs/peak_ledger_run_1781289
early=$base/runs/peak_zoom_lepoch_1782345
step=${2:-160}
test "$#" -le 3
case "$step" in
    160) producer=${3:-1789254} ;;
    320) producer=${3:-1789313} ;;
    *) exit 1 ;;
esac
if [[ $producer == 1796621 ]]; then
    # The split trajectory writes output 4. Its partner is audited before release.
    test "$step" = 320
    cd "$root"
    test "$(realpath .)" = "$root"
    grep -Fxq "$SLURM_JOB_ID $rev $producer" AUDITED
    sha256sum --strict --status -c approved.sha256
    mkdir claimed
    test ! -e output_00001 && test ! -L output_00001
else
    mkdir "$root"; cd "$root"
fi
unset PYTHONOPTIMIZE PYTHONPATH
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 8
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$prior";grep -Fxq 'L14_FIRST_STEP_VERIFIED l' COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$calibrated";grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 calibrated.sha256)
(cd "$early";grep -Fxq LCDM_REFERENCE_EARLY_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
git -C "$repo" show "$rev:provenance/tools/peak_q320_route.py" >peak_q320_route.py
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB peak_q320_route.py "$producer" "$step" >q_route.txt
read -r q num measured first_a <q_route.txt
partner=$q
if [[ $producer == 1796621 ]]; then
    test "$num" = 00004
    test "$q" -ef "$base/runs/peak_split_1796621"
    git -C "$repo" show "$rev:provenance/results/peak_clock_replay_1790754/summary.json" >clock.json
fi
if [[ $step = 320 ]]; then
    first=$base/runs/peak_calibrated_lsegment_1782492
    (cd "$first"; grep -Fxq LCDM_REFERENCE_SEGMENT_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp "$first/ramses_final3d" "$prior/ramses_final3d"
    cmp "$first/calibrated.sha256" "$calibrated/calibrated.sha256"
    cp "$first/epoch.txt" first_epoch.txt
fi
cmp "$prior/effective.nml" <(git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/effective.nml")
cmp "$prior/ramses_final3d" "$early/ramses_final3d"
/home/kjhan/miniconda3/bin/python -IsB - "$measured" "$first_a" "$step" <<'PY'
import math,sys
from pathlib import Path
a,first=map(float,sys.argv[1:3])
if sys.argv[3]=="320":
    previous=float(Path("first_epoch.txt").read_text())
    assert math.isclose(previous,first,rel_tol=1e-11) and first<a
if Path("clock.json").exists():
    import json
    clock = json.loads(Path("clock.json").read_text())
    target = clock["scale_factors"]["320"]
    assert target == clock["scheduled"] and math.isclose(a,target,rel_tol=1.e-11)
    a = target
Path("epoch.txt").write_text(repr(a)+"\n")
PY
target=$(cat epoch.txt)
sed -e 's/^  nstepmax=1$/  nstepmax='"$step"'\n  aexp_step_limit=0.0025/' \
    -e 's/^  slope_type=2$/  slope_type=1/' \
    -e "s/^  aout=1.1$/  match_aout=.true.\n  aout=$target/" "$prior/effective.nml" > candidate.nml
if [[ $producer == 1796621 ]]; then
    cmp candidate.nml effective.nml
    sha256sum --strict --status -c approved.sha256
else
    mv candidate.nml effective.nml
fi
for setting in nrestart=0 nstepmax=$step noutput=1 "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    match_aout=.true. aexp_step_limit=0.0025 slope_type=1 hydro=.true. cosmo=.true. use_mond=.false. use_fftw=.true. cooling=.true. metal=.true. \
    pic=.true. poisson=.true. haardt_madau=.true. sink=.true. agn=.true. smbh=.true. sink_AGN=.true. \
    eps_star=0.01 create_sinks=.true. levelmin=8 levelmax=15 rar_birth_level=14 gamma=1.666666666666667d0 \
    radiation_transport=\'none\' agn_coarse_dump=.false. rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
if [[ $step = 320 ]]; then
    sed -e 's/^  nstepmax=160$/  nstepmax=320/' -e "s/^  aout=.*/  aout=$target/" "$first/effective.nml" | cmp - effective.nml
fi
grep -Fq "feedback_mode='channel_resolved'" effective.nml
budget=$((40*1024**3))
free=$(df -B1 --output=avail . | tail -1)
((free > budget))
cp "$prior/ramses_final3d" .
echo '3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7  ramses_final3d' | sha256sum --strict --status -c -
cp "$calibrated"/{calibrated.sha256,matched.json,summary.json} .
mv summary.json first_step.json
for name in ic{8..14} ssp;do ln -s "$calibrated/$name" .;done
sha256sum --strict --status -c calibrated.sha256
for name in peak_zoom_lepoch peak_eint_gate lcdm_g434_metal_pair;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
echo "Calibrated LCDM L14 zoom $root/effective.nml nstepmax=$step noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One 16-22 GiB dump, no backups, budget=$budget free=$free" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d effective.nml output_policy.txt q_route.txt *epoch.txt *.json *.py ic*/ic_* ssp/* \
    "$prior/inputs.sha256" "$early/artifacts.sha256" "$partner"/{summary.json,artifacts.sha256,full.sha256} > inputs.sha256
if [[ $producer == 1796621 ]]; then
    sha256sum AUDITED approved.sha256 candidate.nml >> inputs.sha256
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE PYTHONPATH
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_COOLING_LEVEL_SUMMARY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
sha256sum --strict --status -c inputs.sha256
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log;do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f";then exit 1;fi
done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1; test "${outputs[0]}" = output_00001; test "${#backups[@]}" = 0
test -f output_00001/COMPLETE; test -s output_00001/data_00001.h5
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB peak_zoom_lepoch.py "$target" > summary.json
sha256sum --strict --status -c inputs.sha256
bytes=0
for f in ./* output_00001/*;do if [[ -f $f && ! -L $f ]];then bytes=$((bytes + $(stat -c %s "$f")));fi;done
test "$bytes" -lt "$budget"
sha256sum inputs.sha256 q_route.json effective.nml epoch.txt summary.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
echo LCDM_REFERENCE_SEGMENT_VERIFIED > COMPLETE
