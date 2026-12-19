#!/bin/bash
#SBATCH --job-name=rar-qpp-resume
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_resume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_resume_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_resume.sbatch")
root=$base/runs/peak_qpp_resume_$SLURM_JOB_ID
prior=$base/runs/peak_qpp_early_q_1790529
build=$base/builds/astra_sequential_seed_build_1782859
cd "$root"
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'touch FAILED' ERR

test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
grep -Fxq "QPP_EARLY_VERIFIED q" "$prior/COMPLETE"
grep -Fxq CLOUD_IDENTITY_VERIFIED "$base/runs/astra_cloud_identity_1782902/COMPLETE"
(cd "$prior"
 grep -Fxq 5a141a311a4a8621474941bea49ddac3d6a94ed8 revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qpp_early_q.sbatch")
 cmp runner.sh <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qpp_early.sh")
 cmp site.json <(git -C "$repo" show "$rev:provenance/results/peak_qpp_zoom_1790373/summary.json")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
cp "$prior/site.json" .
(cd "$build"; grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE
 echo '51f981163672b9eb85ff803539399acee7913e3334a66914da555d0f2ba2cece  artifacts.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 objects.sha256
 for key in NVAR=19 USE_FFTW=1 HDF5=1 SNRT=0 USE_CUDA=0 PHASE0_STELLAR_ENRICHMENT=1 QUMOND_CHEB8=1;do
     grep -Fxq "$key" build_options.txt
 done)
cp "$build/source/bin/ramses_final3d" .
cmp "$prior/ramses_final3d" ramses_final3d
cp "$build/build_options.txt" .
sed -e 's/^ nrestart=0$/ nrestart=1/' -e 's/^ foutput=8$/ foutput=1000000000/' -e '/^ outformat=/a\ informat="hdf5"' "$prior/effective.nml" | cmp - effective.nml
echo "4426b24f135825c5724c7d9c0df30e8eec53c5e7bf5a7917c6d8dcb4bc14da8f  effective.nml" | sha256sum --strict --status -c -
for setting in nrestart=1 nstepmax=9 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    hydro=.true. cosmo=.true. use_mond=.true. use_fftw=.true. cooling=.true. metal=.true. \
    pic=.true. poisson=.true. sink=.true. agn=.true. sink_AGN=.true. create_sinks=.true. smbh=.true. bondi=.true. \
    haardt_madau=.true. eps_star=0.01 rar_composite_birth=.true. rar_birth_level=14 rar_birth_cut=0.5 \
    levelmin=8 levelmax=14 slope_type=1 \
    rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
grep -Fq RAR_QUMOND_SECANT_GUESS_V1 "$prior/rank_0.log"
grep -Fq "feedback_mode='channel_resolved'" effective.nml
grep -Fq "radiation_transport='none'" effective.nml
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
cp "$prior/rank_0.log" reference.log
ln -s "$prior/output_00001" .
for name in ic{8..14} ssp;do ln -s "$prior/$name" .;done
git -C "$repo" show "$rev:provenance/tools/peak_dual_resume.py" > audit.py
echo "q_PP native source metadata, calibrated QUMOND zoom L14 restart 8 to 9. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No new dumps. Budget 2 GiB free=$free" > output_policy.txt
cat output_policy.txt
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
export RAR_QUMOND_SEQUENTIAL_SEED=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
export RAR_HDF5_PRESERVE_HILBERT=1
sha256sum job.sbatch revision.txt effective.nml output_policy.txt reference.log ramses_final3d build_options.txt \
    *.py ssp/* site.json "$prior"/{artifacts,full}.sha256 "$build/artifacts.sha256" > inputs.sha256
grep -Fxq '3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f  ramses_final3d' inputs.sha256
sha256sum --strict --status -c inputs.sha256
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi; done
test -L output_00001
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*)
test "${#outputs[@]}" = 1 && test "${outputs[0]}" = output_00001 && test "${#backups[@]}" = 0 || exit 1
env -u LD_LIBRARY_PATH "$py" -sB audit.py --native-cloud > summary.json
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
"$py" -IsB -c 'from pathlib import Path; assert sum(f.stat().st_size for f in Path(".").iterdir() if f.is_file()) < 2**31'
sha256sum rank_*.log > logs.sha256
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt logs.sha256 summary.json build_options.txt site.json > artifacts.sha256
echo QPP_NATIVE_RESUME_VERIFIED > COMPLETE
