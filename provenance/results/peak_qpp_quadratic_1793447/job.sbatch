#!/bin/bash
#SBATCH --job-name=rar-qpp-quadratic
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=03:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_quadratic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_quadratic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
source_rev=3cfd1e72e0a5907ffe0b6806a4246bc701f9009c
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_quadratic.sbatch")
root=$base/runs/peak_qpp_quadratic_$SLURM_JOB_ID
build=$base/builds/peak_morton_1793431
ref=$base/runs/peak_qpp_p3_epoch_q_1793174
cd "$root"
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
(cd "$build"
 grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 grep -Fxq "$source_rev" revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 objects.sha256
 cmp source/patch/lagRamses/qumond_composite_runtime.f90 <(git -C "$repo" show "$source_rev:patch/lagRamses/qumond_composite_runtime.f90")
 for k in 0 1;do grep -Fq 'PASS quadratic initial guess and secant fallback' "epoch$k.log";done
 for key in QUMOND_CHEB8=1 RAR_POPIII_Q_MPI=1 RAR_POPIII=1 NVAR=19 USE_FFTW=1 HDF5=1 USE_CUDA=0 SNRT=0 PHASE0_STELLAR_ENRICHMENT=1;do
    grep -Fxq "$key" build_options.txt
 done)
(cd "$ref"
 grep -Fxq 'QPP_P3_EPOCH_VERIFIED q' COMPLETE
 grep -Fxq e797299bb97274b509d4762aff420380249af955 revision.txt
 echo 'aa5e174659133e93bb36f723d24e27536316abfb6b2540812f32b677763ee88f  effective.nml' | sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
sed 's/^ nstepmax=9$/ nstepmax=8/;s/^ foutput=8$/ foutput=1000000000/' "$ref/effective.nml" | cmp - effective.nml
for option in nstepmax=8 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true.;do
    grep -Fxq " $option" effective.nml
done
echo "Short q_PP QUMOND trial, z=99, 8 steps, $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps or backups. Budget 4 GiB, free bytes $free." > output_policy.txt
ln -s "$ref" ref
for name in ic{8..14} ssp;do ln -s "$ref/$name" .;done
cp "$ref"/check_{qumond_cosmo_step,grafic_zoom_reader}.py .
cp "$build/source/bin/ramses_final3d" .
for name in peak_dual_speed lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum job.sbatch revision.txt effective.nml output_policy.txt ramses_final3d *.py ic*/ic_* ssp/* "$build/artifacts.sha256" ref/{artifacts,full}.sha256 > inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=2 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_GUESS_SAMPLE=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000000476837158203125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000000476837158203125
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
shopt -s nullglob
outputs=(output_[0-9]* backup_*) logs=(rank_*.log)
test "${#outputs[@]}" = 0
test "${#logs[@]}" = 16
for f in "${logs[@]}";do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f";then exit 1;fi
done
grep -q 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Eq 'RAR_EARLY_GAS_REFINE up to level +22' rank_0.log
test "$(grep -c 'IC/namelist omega_b consistent:' rank_0.log)" -ge 7
unset LD_LIBRARY_PATH
sha256sum rank_*.log > full.sha256
/home/kjhan/miniconda3/bin/python -sB peak_dual_speed.py --quadratic > summary.json
sha256sum --strict --status -c inputs.sha256 full.sha256
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 summary.json > artifacts.sha256
echo QPP_QUADRATIC_VERIFIED > COMPLETE
