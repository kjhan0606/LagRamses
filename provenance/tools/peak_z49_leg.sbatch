#!/bin/bash
#SBATCH --job-name=rar-z49-leg
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=42:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z49_leg_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z49_leg_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/runs
rev=$1
site=$2
origin=$3
stop=$4
parent=$5
receipt=$6
[[ $rev =~ ^[0-9a-f]{40}$ ]]
for id in "$origin" "$stop" "$parent" "$receipt";do [[ $id =~ ^[0-9]+$ ]];done
review=/gpfs/kjhan/RAR_QUMOND/analysis/peak_z49_plan_$receipt
py=/home/kjhan/miniconda3/bin/python
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_z49_leg.sbatch")
root=$base/peak_z49_leg_$SLURM_JOB_ID
cd "$root"
test "$SLURM_NTASKS" = 16
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$site" site.txt
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
test "$(realpath .)" = "$root"
sha256sum --strict --status -c approved.sha256
grep -Fxq "$site $origin $stop $parent $receipt" route.txt
(cd "$review";grep -Fxq "$rev" revision.txt;grep -Fxq Z49_PLAN_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
cmp job.sbatch "$review/runner.sbatch"
cmp effective.nml "$review/${origin}_$stop.nml"
cp "$review"/{template.nml,clock.json} .
for name in peak_z49_leg peak_dual_series peak_dual_segment peak_q320_route;do show tools/$name.py >"$name.py";done
read -r start src dst < <("$py" -sB - "$site" "$origin" "$stop" <<'PY'
from peak_z49_leg import schedule
import sys
a,b,n=schedule(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
print(a,f"{n-1:05d}",f"{n:05d}")
PY
)
case "$site" in
    l_PP)
        mode=63
        initial=$base/peak_dual_series_1782177
        meta=peak_reference_zoom_1781057
        exe=587739a928dfcadb3cb3a1a77084962770e6c91ac08b66bfa7c9b662d962d74d ;;
    q_PP)
        mode=127
        initial=$base/peak_qpp_early_q_1790529
        meta=peak_qpp_zoom_1790373
        exe=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f ;;
    *) exit 2 ;;
esac
if [[ $start = 320 ]];then
    test "$parent" = "$origin"
    if [[ $mode = 63 ]];then
        "$py" -IsB peak_q320_route.py "$origin" 320 >origin.txt
        read -r prior index epoch first <origin.txt
        test "$src" = "$index"
        flag=Q320_VERIFIED
    else
        prior=$base/peak_qpp_segment_$origin
        if [[ $origin = 1797577 ]];then
            (base=/gpfs/kjhan/RAR_QUMOND;source <(show tools/peak_qpp_replay_source.sh);check_qpp_replay "$origin")
        fi
        test "$prior/output_00002" -ef "$base/peak_qpp_segment_1790641/output_00002"
        grep -Fxq bef4d6ce61f190be113a4f08f130d8b6c11ff272 "$prior/revision.txt"
        cmp "$prior/job.sbatch" <(git -C "$repo" show "bef4d6ce61f190be113a4f08f130d8b6c11ff272:provenance/tools/peak_qpp_segment.sbatch")
        flag=QPP_320_VERIFIED
    fi
else
    prior=$base/peak_z49_leg_$parent
    grep -Fxq "$rev" "$prior/revision.txt"
    grep -Fxq "$parent" "$prior/AUDITED"
    cmp job.sbatch "$prior/job.sbatch"
    read -r s o k p r <"$prior/route.txt"
    test "$site $origin $start $receipt" = "$s $o $k $r"
    flag="Z49_LEG_VERIFIED $site $origin $start"
fi
test "$(realpath "$prior")" = "$prior"
(cd "$prior";grep -Fxq "$flag" COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
show results/$meta/summary.json >site.json
if [[ $mode == 127 ]];then cmp "$prior/site.json" site.json;fi
cmp "$initial/ramses_final3d" "$prior/ramses_final3d"
cmp "$initial/summary.json" "$prior/series.json"
cp "$prior"/{ramses_final3d,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,series.json} .
echo "$exe  ramses_final3d" |sha256sum --strict --status -c -
cp "$prior/rank_0.log" parent.log
cp "$prior/summary.json" parent.json
for name in ic{8..14} ssp;do
    test "$prior/$name" -ef "$initial/$name"
    ln -s "$prior/$name" .
done
ln -s "$prior/output_$src" .
test ! -e "output_$dst" && test ! -L "output_$dst"
"$py" -IsB peak_z49_leg.py "$site" "$origin" "$stop" "$prior" >checked.txt
grep -Fxq "$start $stop $src $dst" checked.txt
free=$(df -B1 --output=avail .|tail -1)
((free>2**35))
echo "$site mode=$mode $root/effective.nml nrestart=$src nstepmax=$((stop+1)) noutput=1 aout=1.1 tout=1e100 foutput=$stop fbackup=1e9. One 12-16 GiB checkpoint. No backups. Budget 32 GiB free=$free" >output_policy.txt
sha256sum job.sbatch revision.txt site.txt route.txt effective.nml template.nml checked.txt output_policy.txt ramses_final3d *.py *.json parent.log ssp/* "$prior"/{full,artifacts}.sha256 "$review/artifacts.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE PYTHONPATH
py=/home/kjhan/miniconda3/bin/python

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_SECANT_GUESS=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
if [[ $mode == 127 ]];then export RAR_QUMOND_SEQUENTIAL_SEED=1;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
export RAR_HDF5_PRESERVE_HILBERT=1
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*) logs=(rank_*.log)
test "${#outputs[@]}" = 2
test "${#backups[@]}" = 0
test "${#logs[@]}" = 16
test -L output_$src
test -f output_$dst/COMPLETE
test ! -L output_$dst
env -u LD_LIBRARY_PATH "$py" -sB peak_dual_segment.py z49-leg "$site" "$origin" "$stop" >summary.json
env -u LD_LIBRARY_PATH "$py" -sB - "$site" "$dst" "$stop" <<'PY'
import sys,json
from pathlib import Path
from peak_z49_leg import boundary
boundary(Path("."),sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),json.loads(Path("clock.json").read_text()))
PY
sha256sum --strict --status -c inputs.sha256 approved.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
"$py" -IsB -c 'import sys;from pathlib import Path; assert sum(f.stat().st_size for d in (".",sys.argv[1]) for f in Path(d).iterdir() if f.is_file() and not f.is_symlink()) < 2**35' "output_$dst"
sha256sum rank_*.log output_$dst/{COMPLETE,info_$dst.txt,data_$dst.h5} >full.sha256
sha256sum job.sbatch revision.txt site.txt route.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 *.json >artifacts.sha256
echo "Z49_LEG_VERIFIED $site $origin $stop" >COMPLETE
