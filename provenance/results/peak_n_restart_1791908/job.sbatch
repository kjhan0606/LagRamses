#!/bin/bash
#SBATCH --job-name=rar-n-restart
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=00:50:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_n_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_n_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/runs
rev=$1
site=$2
root=$3
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_n_restart_[a-zA-Z0-9]+$ && $rev =~ ^[a-f0-9]{40}$ ]]
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 16
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_n_restart.sbatch")
cp "$0" job.sbatch
echo "$SLURM_JOB_ID" > jobid.txt
grep -Fxq "$rev" revision.txt
grep -Fxq "$site" site.txt
sha256sum --strict --status -c approved.sha256
case "$site" in
    l_PP)
        prior=$base/peak_dual_newton_1782256
        flag=REFERENCE_NEWTON_VERIFIED
        pin=7fae8c08aae534bc68b3718eb797057e72e92d0e
        exe=587739a928dfcadb3cb3a1a77084962770e6c91ac08b66bfa7c9b662d962d74d ;;
    q_PP)
        prior=$base/peak_qpp_early_n_1790597
        flag='QPP_EARLY_VERIFIED n'
        pin=a46255937056eefe02a3026010538e2385d858c3
        exe=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f ;;
    *) exit 2 ;;
esac
(cd "$prior"
 grep -Fxq "$flag" COMPLETE
 grep -Fxq "$pin" revision.txt
 grep -Fxq "14e968e6c9c16be4bed78d15bcb8ef41069b3f0fc94cca638d9beb0dbe2559d2  effective.nml" inputs.sha256
 grep -Fxq "$exe  ramses_final3d" inputs.sha256
 test "$(grep -c '  ic[0-9]' inputs.sha256)" = 70
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
sed -e 's/^ nrestart=0$/ nrestart=1/' -e 's/^ foutput=8$/ foutput=1000000000/' \
    -e '/^ outformat=/a\ informat="hdf5"' "$prior/effective.nml" | cmp - effective.nml
for setting in nrestart=1 nstepmax=9 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    hydro=.true. cosmo=.true. use_mond=.false. use_fftw=.true. cooling=.true. metal=.true. \
    pic=.true. poisson=.true. sink=.true. agn=.true. sink_AGN=.true. create_sinks=.true. smbh=.true. bondi=.true. \
    haardt_madau=.true. eps_star=0.01 rar_composite_birth=.true. rar_birth_level=14 rar_birth_cut=0.5 \
    levelmin=8 levelmax=14 slope_type=1 'informat="hdf5"' rt=.false. dust_mass_enabled=.false. \
    abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
cp "$prior"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py,ramses_final3d} .
cp "$prior/rank_0.log" reference.log
for name in ic{8..14} ssp output_00001;do ln -s "$prior/$name" .;done
git -C "$repo" show "$rev:provenance/tools/peak_dual_resume.py" > audit.py
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
echo "$site baryon-only Newtonian restart 8 to 9. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero new dumps and backups. Budget 2 GiB free=$free" |tee output_policy.txt
sha256sum job.sbatch revision.txt site.txt jobid.txt effective.nml approved.sha256 output_policy.txt reference.log \
    ramses_final3d *.py ssp/* "$prior"/{inputs,artifacts,full}.sha256 > inputs.sha256
grep -Fxq "$exe  ramses_final3d" inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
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
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=0
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_HDF5_PRESERVE_HILBERT=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } >launcher.log 2>timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . 16
shopt -s nullglob
outputs=(output_[0-9]* backup_[0-9]*) logs=(rank_*.log)
test "$(printf '%s\n' "${outputs[@]}")" = output_00001
test -L output_00001
test "${#logs[@]}" = 16
for log in rank_*.log;do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|neg_cells= *[1-9]' "$log";then exit 1;fi
done
unset LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB audit.py --newtonian > summary.json
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
sha256sum rank_*.log > logs.sha256
sha256sum job.sbatch revision.txt jobid.txt effective.nml site.txt output_policy.txt inputs.sha256 timing.txt \
    logs.sha256 summary.json > artifacts.sha256
echo "NEWTON_RESTART_VERIFIED $site" > COMPLETE
