#!/bin/bash
#SBATCH --job-name=rar-g434-q-parent-translate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_parent_translate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_parent_translate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned analysis revision}
parent=$base/runs/g434_qumond_parent_target_${2:?verified z49 parent job}
script=provenance/tools/g434_qumond_parent_translate
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
(cd "$parent"; grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
budget=$((8*1024**3))
icbudget=$((512*1024**2))
test "$free" -gt "$((budget+icbudget))"
out=$base/runs/g434_qumond_parent_translate_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$parent" > parent_path.txt
ln -s "$parent"/{ramses_final3d,ssp} .
cp "$parent/effective.nml" .
for field in cosmo=.true. hydro=.true. poisson=.true. pic=.true. sink=.false. rt=.false. \
    levelmin=8 levelmax=9 ngridtot=8000000 'm_refine=-1.' nstepmax=600 noutput=1 aout=0.020 \
    tout=1.0d100 foutput=1000000000 fbackup=1000000000 use_mond=.true. use_fftw=.true. \
    cooling=.true. metal=.true. sink_AGN=.false. agn=.false. dust_mass_enabled=.false. \
    abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' "Fixed 256 cubed QUMOND periodic parent, seven IC fields shifted by (17,37,53) cells." \
    "Identical binary and effective namelist to parent $parent. Cooling and metal channels retained, sinks/AGN off." \
    "noutput=1 aout=0.020 (z=49) tout=1e100 foutput=fbackup=1e9; no backups." \
    "One snapshot estimated 3.63 GB, budget $budget bytes, translated IC budget $icbudget bytes." \
    "effective_namelist=$out/effective.nml free_bytes=$free" > output_policy.txt
cat output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_translate,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
 env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" prepare "$parent/ic8" "$out/ic8"
sha256sum job.sbatch revision.txt parent_path.txt effective.nml output_policy.txt provenance/tools/*.py tests/*.py \
  "$parent/artifacts.sha256" ramses_final3d ic8/ic_* > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1
test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" verify "$parent" "$out"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 translation.json timing.txt rank_*.log output_00001/{COMPLETE,data_00001.h5,info_00001.txt} > artifacts.sha256
echo G434_PARENT_TRANSLATION_MEASURED > COMPLETE
