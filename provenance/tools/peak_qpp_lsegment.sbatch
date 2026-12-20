#!/bin/bash
#SBATCH --job-name=rar-qpp-lsegment
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=22:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_lsegment_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_lsegment_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_lsegment.sbatch")
root=$base/runs/peak_qpp_lsegment_$SLURM_JOB_ID
prior=$base/runs/peak_qpp_first_l_1790426
early=$base/runs/peak_qpp_early_l_1790530
step=${2:-160}
case "$step" in
    160)
        partner=$base/runs/peak_qpp_segment_1790641
        qflag=QPP_SEGMENT_VERIFIED
        qrev=84b15e84ec3431aa1fdf1b338d0cd3874d5c8e14
        target=0.011699877790578905
        deck=561793aac0f6f6d70ec4a105fc2d2a9b23d74607c25280caa04be177663530c5
        marker=QPP_LCDM_SEGMENT_VERIFIED ;;
    320)
        qid=${3:-1790730}
        if [[ $qid != 1790730 ]];then
            source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_replay_source.sh")
            check_qpp_replay "$qid"
        fi
        partner=$base/runs/peak_qpp_segment_$qid
        qflag=QPP_320_VERIFIED
        qrev=bef4d6ce61f190be113a4f08f130d8b6c11ff272
        target=0.01387312356273937
        deck=733d31236b1a3986192943c1fef3b69c14bb305d1e6aa675677077c2c7d9d626
        marker=QPP_LCDM_320_VERIFIED ;;
    *) exit 2 ;;
esac
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 8
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
cp "$0" job.sbatch
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
(cd "$prior";grep -Fxq 'QPP_STEP_VERIFIED l' COMPLETE
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qpp_first_l_1790426/artifacts.sha256")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$early";grep -Fxq 'QPP_EARLY_VERIFIED l' COMPLETE
 grep -Fxq 5a141a311a4a8621474941bea49ddac3d6a94ed8 revision.txt
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
(cd "$partner";grep -Fxq "$qflag" COMPLETE
 grep -Fxq "$qrev" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qpp_segment.sbatch")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
cmp "$partner/site.json" "$prior/site.json"
cmp "$early/site.json" "$prior/site.json"
cmp "$early/ramses_final3d" "$prior/ramses_final3d"
if [[ $step == 320 ]];then
    first=$base/runs/peak_qpp_lsegment_1790654
    (cd "$first";grep -Fxq QPP_LCDM_SEGMENT_VERIFIED COMPLETE
     grep -Fxq f8207f2ebfd8f7aca4f111193fcc61ccc905f07a revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
    cmp "$first/ramses_final3d" "$prior/ramses_final3d"
    cmp "$first/site.json" "$prior/site.json"
    for name in ic{8..14} ssp;do test "$prior/$name" -ef "$first/$name";done
    cp "$first/epoch.txt" first_epoch.txt
fi
/home/kjhan/miniconda3/bin/python -IsB - "$partner" "$target" "$step" <<'PY'
from pathlib import Path
import json, math, sys, h5py
root=Path(sys.argv[1])
report=json.loads((root/"summary.json").read_text())
step=int(sys.argv[3])
num={160:"00002",320:"00003"}[step]
if step==320:
    previous=float(Path("first_epoch.txt").read_text())
    parent=json.loads((root/"parent.json").read_text())
    assert parent["checkpoint_step"]==160 and math.isclose(parent["aexp"],previous,rel_tol=1e-11)
    assert previous<float(sys.argv[2])
with h5py.File(root/f"output_{num}/data_{num}.h5") as f:
    h=f["header"].attrs
    assert h["nstep_coarse"].item()==h["qumond_source_generation"].item()==report["checkpoint_step"]==step
    assert h["qumond_source_mode"].item()==127 and h["qumond_birth_level"].item()==14
    for epoch in (report["aexp"],h["aexp"].item()):
        assert math.isclose(epoch,float(sys.argv[2]),rel_tol=1.e-11)
Path("epoch.txt").write_text(sys.argv[2]+"\n")
PY
sed -e "s/^  nstepmax=1$/  nstepmax=$step/" -e 's/^  aexp_step_limit=.*/  aexp_step_limit=0.0025/' \
    -e "s/^  aout=1.1$/  match_aout=.true.\\n  aout=$target/" "$prior/effective.nml" | cmp - effective.nml
echo "$deck  effective.nml" | sha256sum --strict --status -c -
for setting in nrestart=0 nstepmax=$step noutput=1 "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    match_aout=.true. aexp_step_limit=0.0025 slope_type=1 hydro=.true. cosmo=.true. use_mond=.false. use_fftw=.true. cooling=.true. metal=.true. \
    pic=.true. poisson=.true. haardt_madau=.true. sink=.true. agn=.true. smbh=.true. sink_AGN=.true. \
    eps_star=0.01 create_sinks=.true. levelmin=8 levelmax=15 rar_birth_level=14 gamma=1.666666666666667d0 \
    radiation_transport=\'none\' agn_coarse_dump=.false. rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
grep -Fq "feedback_mode='channel_resolved'" effective.nml
budget=$((40*1024**3))
free=$(df -B1 --output=avail . | tail -1)
((free > budget))
cp "$prior/ramses_final3d" .
echo '3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7  ramses_final3d' | sha256sum --strict --status -c -
cp "$prior"/site.json .
cp "$prior/summary.json" first_step.json
for name in ic{8..14} ssp;do
    test "$prior/$name" -ef "$early/$name"
    ln -s "$prior/$name" .
done
for name in peak_zoom_lepoch peak_eint_gate lcdm_g434_metal_pair;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
echo "q_PP LCDM L14 zoom $root/effective.nml nstepmax=$step noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One 16-22 GiB dump, no backups, budget=$budget free=$free" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d effective.nml output_policy.txt *epoch.txt *.json *.py ic*/ic_* ssp/* \
    "$prior/inputs.sha256" "$early/artifacts.sha256" "$partner"/{summary.json,artifacts.sha256,full.sha256} > inputs.sha256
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
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --kill-on-bad-exit=1 --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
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
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > full.sha256
sha256sum job.sbatch revision.txt inputs.sha256 effective.nml output_policy.txt epoch.txt first_step.json site.json summary.json timing.txt full.sha256 > artifacts.sha256
echo "$marker" > COMPLETE
