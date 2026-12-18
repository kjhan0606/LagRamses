#!/bin/bash
#SBATCH --job-name=rar-n14-control
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=05:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_newton_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_newton_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_dual_newton.sbatch")
root=$base/runs/peak_dual_newton_$SLURM_JOB_ID
prior=$base/runs/peak_dual_l14_1776485
build=$base/builds/peak_dual_birth_1776581
expected=DUAL_MASK_STEP_VERIFIED
q=$base/runs/peak_dual_series_1776625
qflag=DUAL_SERIES_VERIFIED
if [[ ${2:-early} == reference ]];then
    prior=$base/runs/astra_peak_dual_reference_1781562
    q=$base/runs/peak_dual_series_1782177
    expected=REFERENCE_DUAL_MASK_STEP_VERIFIED
    qflag=REFERENCE_SERIES_VERIFIED
    grep -Fxq "$SLURM_JOB_ID" "$root/AUDITED"
    cmp "$q/ramses_final3d" "$build/source/bin/ramses_final3d"
    for name in ic{8..14} ssp;do test "$(realpath "$prior/$name")" = "$(realpath "$q/$name")";done
fi
cd "$root"
mkdir claimed
test "$rev" = "$(cat revision.txt)"
sha256sum --strict --status -c approved.sha256
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 34359738368
(cd "$prior";grep -Fxq "$expected" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$q";grep -Fxq "$qflag" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
case ${2:-early} in
    reference) steps=9;dump=8;marker=REFERENCE_NEWTON_VERIFIED ;;
    early) steps=9;dump=8;marker=DUAL_NEWTON_VERIFIED ;;
    extended)
        steps=161;dump=160;marker=DUAL_NEWTON_EXTENDED_VERIFIED
        prefix=$base/runs/peak_dual_newton_1777551
        (cd "$prefix";grep -Fxq DUAL_NEWTON_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
        cmp "$prefix/ramses_final3d" "$build/source/bin/ramses_final3d"
        cp "$prefix/summary.json" prefix.json ;;
    *) exit 2 ;;
esac
sed -e 's/^ use_mond=.true.$/ use_mond=.false./' -e "s/^ nstepmax=9$/ nstepmax=$steps/" -e "s/^ foutput=8$/ foutput=$dump/" "$q/effective.nml" | cmp - effective.nml
grep -Fxq " use_mond=.false." effective.nml
cp "$q/summary.json" qumond.json
cp "$build/source/bin/ramses_final3d" .
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
cp "$prior/summary.json" baseline.json
for name in ic{8..14} ssp;do ln -s "$prior/$name" .;done
git -C "$repo" show "$rev:provenance/tools/peak_dual_newton.py" > audit.py
git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > peak_dual_series.py
printf '%s\n' "L14 Newtonian baryon-only control from z=99." \
  "Effective namelist $root/effective.nml, noutput=1 aout=1.1 tout=1e100 foutput=$dump fbackup=1e9." \
  "One step-$dump checkpoint estimated 12-16 GiB, storage budget 32 GiB, free bytes $free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt baseline.json qumond.json ramses_final3d *.py ic*/ic_* ssp/* "$build/artifacts.sha256" "$prior/artifacts.sha256" "$q/artifacts.sha256" > inputs.sha256
if [[ $steps == 161 ]];then sha256sum prefix.json "$prefix/artifacts.sha256" >> inputs.sha256;fi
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
if [[ ${2:-early} == reference ]];then export RAR_QUMOND_SECANT_GUESS=1;fi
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
test "${#outputs[@]}" = 1 && test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
env -u LD_LIBRARY_PATH "$py" -sB audit.py > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(stat -c %s output_00001/data_00001.h5)" -lt 34359738368
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > full.sha256
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 summary.json > artifacts.sha256
echo "$marker" > COMPLETE
