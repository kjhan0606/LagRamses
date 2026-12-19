#!/bin/bash
#SBATCH --job-name=rar-cut13-nine
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_series_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_series_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cut13_series.sbatch")
root=$base/runs/peak_cut13_series_$SLURM_JOB_ID
prior=$base/runs/peak_dual_l14_1776485
build=$base/builds/peak_dual_birth_1776581
cd "$root"
mkdir claimed
test "$rev" = "$(cat revision.txt)"
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 17179869184
(cd "$prior";grep -Fxq "DUAL_MASK_STEP_VERIFIED" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq QUMOND_CHEB8=1 "$build/build_options.txt"
model=$2
[[ $model == q || $model == n ]]
audit=$base/analysis/peak_cut13_reaudit_$3
(cd "$audit";grep -Fxq CUT13_PAIR_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
gate=$audit/$model
(cd "$gate";grep -Fxq "CUT13_STEP_VERIFIED $model" COMPLETE;sha256sum --strict --status -c full.sha256)
cp "$gate/summary.json" baseline.json
count=${4:-9}
case $count in
    9) marker=CUT13_SERIES_VERIFIED ;;
    17)
        marker=CUT13_HALF_VERIFIED
        grep -Fxq "$SLURM_JOB_ID" AUDITED ;;
    161)
        marker=CUT13_EXTENDED_VERIFIED
        prefix=$base/runs/peak_cut13_series_1778153
        if [[ $model == n ]];then prefix=$base/runs/peak_cut13_series_1778154;fi
        (cd "$prefix";grep -Fxq "CUT13_SERIES_VERIFIED $model" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
        cmp "$prefix/ramses_final3d" "$build/source/bin/ramses_final3d"
        cp "$prefix/summary.json" prefix.json
        sed -e 's/^ nstepmax=9$/ nstepmax=161/' -e 's/^ foutput=8$/ foutput=160/' "$prefix/effective.nml" | cmp - effective.nml ;;
    *) exit 2 ;;
esac
dump=$((count-1))
sed -e "s/^ nstepmax=1$/ nstepmax=$count/" -e "s/^ foutput=1000000000$/ foutput=$dump/" "$gate/effective.nml" | cmp - effective.nml
ref=$base/runs/peak_dual_series_1776625
check=$base/analysis/peak_cut13_inputs_1778097
(cd "$check";grep -Fxq CUT13_INPUTS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$ref";grep -Fxq DUAL_SERIES_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq GITHASH=458ee76b677dd8be276a1ee22f3b94fcb86e84bd "$build/build_options.txt"
git -C "$repo" show "$rev:provenance/tools/peak_cut13_deck.py" > deck.py
git -C "$repo" show "$rev:provenance/tools/peak_cut13_series.py" > audit.py
git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > peak_dual_series.py
/home/kjhan/miniconda3/bin/python -IsB deck.py "$model" "$count" "$ref/effective.nml" | cmp - effective.nml
sha256sum --strict --status -c approved.sha256
cp "$build/source/bin/ramses_final3d" .
cmp ramses_final3d "$ref/ramses_final3d"
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,masks.json} .
cp "$ref/summary.json" reference.json
for name in ic{8..13} ssp;do ln -s "$prior/$name" .;done
echo "From z=99, $count L13 hydro steps $model. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=$dump fbackup=1e9 one step-$dump dump estimated 4-6 GiB no backups. Budget 16 GiB free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt reference.json masks.json baseline.json ramses_final3d *.py ic*/ic_* ssp/* "$build/artifacts.sha256" "$prior/artifacts.sha256" "$check/artifacts.sha256" "$audit/artifacts.sha256" > inputs.sha256
if [[ $count == 161 ]];then sha256sum prefix.json "$prefix/artifacts.sha256" >> inputs.sha256;fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=13

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
if [[ $count == 17 ]];then export RAR_QUMOND_EVOLVE_DT=0.02125;fi
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1
test -f output_00001/COMPLETE
test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -sB audit.py "$model" "$count" > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 17179869184
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > full.sha256
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 summary.json > artifacts.sha256
echo "$marker $model" > COMPLETE
