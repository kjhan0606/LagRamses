#!/bin/bash
#SBATCH --job-name=rar-q14-split
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=1-18:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_split_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_split_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
receipt=$2
stop=$3
producer=$4
pin=91845fdcd8972e10a80d76be1a19c969cf8f7b46
[[ $rev =~ ^[0-9a-f]{40}$ && $receipt =~ ^[0-9]+$ && $producer =~ ^[0-9]+$ ]]
[[ $stop = 240 || $stop = 320 ]]
show(){ git -C "$repo" show "$1:provenance/tools/$2"; }
root=$base/runs/peak_split_$SLURM_JOB_ID
old=$base/runs/peak_q320_1789313
review=$base/analysis/peak_q320_preflight_$receipt
cd "$root"
test "$(realpath .)" = "$root"
test "$SLURM_NTASKS" = 16
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
grep -Fxq "$stop $producer $receipt" transition.txt
sha256sum --strict --status -c approved.sha256
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cmp job.sbatch <(show "$rev" peak_q320_split.sbatch)
(cd "$review";grep -Fxq "$rev" revision.txt;grep -Fxq PEAK_SPLIT_READY COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp job.sbatch "$review/split.sbatch"
cmp effective.nml "$review/step$stop.nml"
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 68719476736
unset PYTHONOPTIMIZE PYTHONPATH
py=/home/kjhan/miniconda3/bin/python
if [[ $stop = 240 ]];then
    test "$producer" = 1789313
    prior=$base/runs/peak_calibrated_segment_1782466
    marker=REFERENCE_DUAL_L14_SEGMENT_VERIFIED
    src=00002
    dst=00003
    sacct -nXP -j 1789313 --format=JobIDRaw,JobName,State,User >accounting.txt
    env -u LD_LIBRARY_PATH "$py" -IsB "$review/guard.py" timeout "$old"
    (cd "$old";sha256sum --strict --status -c approved.sha256 inputs.sha256)
else
    prior=$base/runs/peak_split_$producer
    marker=Q240_VERIFIED
    src=00003
    dst=00004
    grep -Fxq "$rev" "$prior/revision.txt"
    grep -Fxq "240 1789313 $receipt" "$prior/transition.txt"
fi
(cd "$prior";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
cp "$prior"/{ramses_final3d,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,series.json} .
cmp ramses_final3d "$old/ramses_final3d"
cp "$prior/summary.json" parent.json
cp "$prior/rank_0.log" parent.log
for name in ic{8..14} ssp output_$src;do test -d "$prior/$name";ln -s "$prior/$name" .;done
test ! -e output_$dst && test ! -L output_$dst
show "$pin" peak_dual_series.py >peak_dual_series.py
cp "$review/audit$stop.py" audit.py
cp "$review/boundary.py" .
env -u LD_LIBRARY_PATH "$py" -IsB boundary.py "$src" "$((stop-80))" parent.json
echo "L14 QUMOND step $stop. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=$stop fbackup=1e9. One 10-16 GiB HDF5 dump. Budget 32 GiB free=$free" >output_policy.txt
sha256sum job.sbatch revision.txt transition.txt effective.nml output_policy.txt parent.log *.json ramses_final3d *.py ssp/* "$prior"/{artifacts,full}.sha256 "$review/artifacts.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=14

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
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
export RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_SECANT_GUESS=1
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$pin:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi; done
test -L output_$src
test -f output_$dst/COMPLETE
test ! -L output_$dst
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_*)
test "${#outputs[@]}" = 2
test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -sB audit.py continue >summary.json
env -u LD_LIBRARY_PATH "$py" -IsB boundary.py "$dst" "$stop" summary.json
sha256sum --strict --status -c inputs.sha256 approved.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
sha256sum rank_*.log output_$dst/{COMPLETE,info_$dst.txt,data_$dst.h5} >full.sha256
sha256sum job.sbatch revision.txt transition.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 summary.json >artifacts.sha256
echo "Q${stop}_VERIFIED" >COMPLETE
