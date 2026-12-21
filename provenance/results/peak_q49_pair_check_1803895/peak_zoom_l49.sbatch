#!/bin/bash
#SBATCH --job-name=rar-zoom-l49
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=40:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_l49_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_l49_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_l49.sbatch")
root=$base/runs/peak_zoom_l49_$SLURM_JOB_ID
site=$2
test "$#" -eq 2 || [[ $# == 3 && $3 == split ]]
case $site in
    l_PP)
        prior=$base/runs/peak_calibrated_lsegment_1789434
        flag=LCDM_REFERENCE_SEGMENT_VERIFIED
        script=peak_calibrated_lsegment.sbatch
        partner=$base/runs/peak_zoom_q49_1790789
        if [[ ${3:-} == split ]];then
            prior=$base/runs/peak_calibrated_lsegment_1798653
            partner=$base/runs/peak_z49_leg_1799209
        fi
        mode=63 ;;
    q_PP)
        prior=$base/runs/peak_qpp_lsegment_1790736
        flag=QPP_LCDM_320_VERIFIED
        script=peak_qpp_lsegment.sbatch
        partner=$base/runs/peak_zoom_q49_1790790
        if [[ ${3:-} == split ]];then
            prior=$base/runs/peak_qpp_lsegment_1797593
            partner=$base/runs/peak_z49_leg_1803889
        fi
        mode=127 ;;
    *) exit 2 ;;
esac
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 8
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
grep -Fxq "$site" site.txt
cp "$0" job.sbatch
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
(cd "$prior";grep -Fxq "$flag" COMPLETE
 cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/$script")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256
 if [[ $mode == 127 ]];then sha256sum --strict --status -c full.sha256;fi)
target=0.02000715729523397
step=621
test "$(grep -c '  ic[0-9]' "$prior/inputs.sha256")" = 105
if [[ ${3:-} == split ]];then
    test "$(realpath .)" = "$root"
    sha256sum --strict --status -c approved.sha256
    for name in peak_z49_chain peak_z49_leg peak_q320_route;do
        git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
    done
    /home/kjhan/miniconda3/bin/python -sB peak_z49_chain.py complete "$site" >chain.json
    meta=peak_reference_zoom_1781057
    if [[ $site == q_PP ]];then
        source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_replay_source.sh")
        check_qpp_replay 1797577
        meta=peak_qpp_zoom_1790373
    fi
    git -C "$repo" show "$rev:provenance/results/$meta/summary.json" >site.json
    if [[ $site == q_PP ]];then cmp "$prior/site.json" site.json;fi
    cmp "$partner/site.json" site.json
    echo "$target" >epoch.txt
else
(cd "$partner";grep -Fxq "ZOOM_Q49_VERIFIED $site" COMPLETE
 grep -Fxq a2d109f8a825745c8531336520167cceb1ff451d revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_zoom_q49.sbatch")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
cp "$partner/site.json" .
if [[ $mode == 127 ]];then cmp "$prior/site.json" site.json;fi
/home/kjhan/miniconda3/bin/python -IsB - "$partner" "$target" "$prior" "$mode" "$site" <<'PY'
from pathlib import Path
import json, math, sys, h5py
root=Path(sys.argv[1])
report=json.loads((root/"summary.json").read_text())
parent=json.loads((root/"parent.json").read_text())
previous=float((Path(sys.argv[3])/"epoch.txt").read_text())
assert json.loads(Path("site.json").read_text())["site"]==sys.argv[5]
assert parent["checkpoint_step"]==320 and math.isclose(parent["aexp"],previous,rel_tol=1.e-11)
with h5py.File(root/"output_00004/data_00004.h5") as f:
    h=f["header"].attrs
    assert h["nstep_coarse"].item()==h["qumond_source_generation"].item()==report["checkpoint_step"]==621
    assert h["qumond_source_mode"].item()==int(sys.argv[4]) and h["qumond_birth_level"].item()==14
    for epoch in (report["aexp"],h["aexp"].item()):
        assert math.isclose(epoch,float(sys.argv[2]),rel_tol=1.e-11)
Path("epoch.txt").write_text(sys.argv[2]+"\n")
PY
fi
sed -e 's/^  nstepmax=320$/  nstepmax=621/' -e "s/^  aout=.*/  aout=$target/" "$prior/effective.nml" | cmp - effective.nml
echo "ef6e9c985fca7161b85f8d939120ff5a35b1eab852898e115a7fe01215e2bb5c  effective.nml" | sha256sum --strict --status -c -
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
cp "$prior/first_step.json" first_step.json
for name in ic{8..14} ssp;do
    ln -s "$prior/$name" .
done
for name in peak_zoom_lepoch peak_eint_gate lcdm_g434_metal_pair;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
echo "$site LCDM L14 zoom $root/effective.nml nstepmax=$step noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One 16-22 GiB dump, no backups, budget=$budget free=$free" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d effective.nml output_policy.txt *epoch.txt *.json *.py ic*/ic_* ssp/* \
    "$prior/inputs.sha256" "$prior/artifacts.sha256" "$partner"/{summary.json,artifacts.sha256,full.sha256} > inputs.sha256
if [[ ${3:-} == split ]];then sha256sum AUDITED approved.sha256 site.txt >> inputs.sha256;fi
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
sha256sum job.sbatch site.txt revision.txt inputs.sha256 effective.nml output_policy.txt epoch.txt first_step.json site.json summary.json timing.txt full.sha256 > artifacts.sha256
echo "ZOOM_L49_VERIFIED $site" > COMPLETE
