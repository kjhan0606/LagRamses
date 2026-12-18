#!/bin/bash
#SBATCH --job-name=rar-q-ledger
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --mem-per-cpu=20G
#SBATCH --cpus-per-task=1
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_qrun_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_qrun_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ledger_qrun.sbatch")
root=$base/runs/peak_ledger_qrun_$SLURM_JOB_ID
ref=$base/runs/peak_pilot_l14_1775743_q
build=$base/builds/peak_ledger_1780782
marker=Q_LEDGER_BUILD_VERIFIED
if [[ ${3:-} == accuracy ]];then
    test "$2" = reference
    build=$base/builds/peak_q_accuracy_1781328
    marker=Q_ACCURACY_BUILT
fi
cd "$root";mkdir claimed
(cd "$ref";grep -Fxq 'L14_FIRST_STEP_VERIFIED q' COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp effective.nml "$ref/effective.nml"
cp "$ref"/{*.py,registration.json} .
cp "$ref/summary.json" baseline.json
cp "$build/ramses_final3d" .
case "${2:-pilot}" in
pilot) ln -s "$ref"/{ic8,ic9,ic10,ic11,ic12,ic13,ic14,ssp} .;;
reference)
    sha256sum -c --strict staged.sha256
    zoom=$base/initial_conditions/peak_reference_zoom_1781057
    cmp "$zoom/products.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/products.sha256")
    cmp "$ref/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/${ref##*/}/inputs.sha256")
    (cd "$zoom";grep -Fxq PAIRED_REFERENCE_L14_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
    ln -s "$ref/ssp" .
    git -C "$repo" show "$rev:provenance/tools/peak_reference_fields.py" > reference_fields.py
    env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB reference_fields.py q "$ref" "$zoom"
    sha256sum ic*/ic_* "$zoom/products.sha256" > calibrated.sha256;;
*) exit 2;;
esac
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in peak_ledger_qcheck peak_ledger_check;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
if [[ $marker == Q_ACCURACY_BUILT ]];then
    cmp calibrated.sha256 "$base/runs/peak_ledger_qrun_1781290/calibrated.sha256"
    cmp "$build/probe.inc" <(git -C "$repo" show "$rev:provenance/tools/peak_q_accuracy.inc")
    git -C "$repo" show "$rev:provenance/tools/peak_q_accuracy_check.py" > accuracy_check.py
fi
budget=8589934592
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
level=14
model=q
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "QUMOND $marker one synchronized zoom step, $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9, no dumps, budget=$budget free=$free" > output_policy.txt
sha256sum *.py effective.nml registration.json baseline.json job.sbatch revision.txt output_policy.txt ramses_final3d "$ref/inputs.sha256" "$build/artifacts.sha256" > inputs.sha256
if [[ -f calibrated.sha256 ]];then sha256sum calibrated.sha256 staged.sha256 >> inputs.sha256;fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0 && test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -B qumond_g434_sources.py audit rank_0.log --expected-steps 1 --timestep-cap 0.01 --adaptive --registration registration.json > summary.json
sha256sum sent.* owner.* > ledger.sha256
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH "$py" -sB peak_ledger_qcheck.py > ledger.json
sha256sum --strict --status -c inputs.sha256 ledger.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 job.sbatch revision.txt effective.nml output_policy.txt rank_*.log summary.json ledger.json ledger.sha256 peak_ledger*.py baseline.json timing.txt > artifacts.sha256
if [[ -f calibrated.sha256 ]];then
    sha256sum --strict --status -c calibrated.sha256
    sha256sum calibrated.sha256 staged.sha256 >> artifacts.sha256
    if [[ $marker == Q_ACCURACY_BUILT ]];then
        "$py" -IsB accuracy_check.py > force.json
        sha256sum accuracy_check.py force.json >> artifacts.sha256
        echo Q_ACCURACY_MEASURED > COMPLETE
    else
        echo "REFERENCE_LEDGER_VERIFIED q" > COMPLETE
    fi
    exit 0
fi
echo Q_LEDGER_VERIFIED > COMPLETE
