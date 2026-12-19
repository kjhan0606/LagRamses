#!/bin/bash
#SBATCH --job-name=rar-birth-release
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_birth_release_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_birth_release_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
steps=${2:-8}
birth=${3:-7}
[[ $birth == 6 || $birth == 7 ]]
interval=$steps
case "$steps" in
    8) dt=0.05; interval=1000000000 ;;
    40) dt=0.01 ;;
    80) dt=0.005 ;;
    160) dt=0.0025 ;;
    *) exit 2 ;;
esac
build=$base/builds/astra_sequential_seed_build_1782859
scheme=${4:-global}
case $scheme in
    global)
        source_rev=c457998ace4241202918e62e8348244ed976f9fa
        binary=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f ;;
    tagged)
        [[ $birth == 7 ]]
        build=$base/builds/peak_dual_birth_1791551
        source_rev=d7a1072f72438a16ad80f17bbeb17616b4fe2b9f
        binary=${5:?audited binary sha256}
        [[ $binary =~ ^[0-9a-f]{64}$ ]] ;;
    *) exit 2 ;;
esac
prior=$base/runs/peak_dual_restart_1776598
root=$base/runs/peak_birth_release_$SLURM_JOB_ID
cd "$root"
test "$SLURM_NTASKS" = 4
grep -Fxq "$SLURM_JOB_ID $rev" AUDITED
mkdir claimed
trap 'echo "Failure on line $LINENO" >FAILED' ERR
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_birth_release.sbatch")
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_birth_release.sh" >deck.sh
git -C "$repo" show "$rev:provenance/tools/peak_birth_release.py" >measure.py
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" >cooling.sh
cmp "$prior/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_dual_restart_1776598/inputs.sha256")
(cd "$prior";grep -Fxq DUAL_BIRTH_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256)
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;grep -Fxq QUMOND_CHEB8=1 build_options.txt
 grep -Fxq "$source_rev" revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
ln -s "$prior"/{ssp,ic3,ic4,ic5} .
cp "$build/source/bin/ramses_final3d" .
echo "$binary  ramses_final3d"|sha256sum --strict -c -
sha256sum --strict -c staged.sha256
for mode in held early;do
    cmp "$mode/effective.nml" <(bash deck.sh "$mode" "$steps" "$birth" "$scheme" < "$prior/continuous/effective.nml")
    for key in noutput=1 aout=1.1 tout=1.0d100 foutput=$interval fbackup=1000000000 nrestart=0 nstepmax=$steps \
        levelmin=3 levelmax=10 nsubcycle=10*1 ngridtot=120000 nparttot=65536 rar_birth_level=$birth rar_birth_cut=0.5 \
        q_refine_holdback=.true. rar_composite_birth=.true. m_refine=60.,7.02,8.,8.,6*1.d9 \
        hydro=.true. pic=.true. cosmo=.true. poisson=.true. use_mond=.true. use_fftw=.true. maxiter_fine=100 \
        abort_on_mg_nonconvergence=.true. slope_type=9 "riemann='llf'" cooling=.true. metal=.true. haardt_madau=.true. \
        eps_star=0.01 n_star=1.0 del_star=200. m_star=0.1 sink=.true. agn=.true. sink_AGN=.true. nsinkmax=16 Mseed=1.d5 \
        rt=.false. dust_mass_enabled=.false. agn_coarse_dump=.false.;do
        grep -Fxq " $key" "$mode/effective.nml"
    done
    cp "$mode/effective.nml" "$mode.nml"
done
if [[ $scheme == tagged ]];then
    grep -Fxq " nlevel_collapse=0" early.nml
    grep -Fxq " rar_early_gas_refine=.true." early.nml
    cmp held.nml <(sed '/^ rar_early_gas_refine=.true.$/d' early.nml)
else
    cmp early.nml <(sed 's/^ nlevel_collapse=0$/ nlevel_collapse=1/' held.nml)
fi
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
echo "z49 $root/{held,early}/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=$interval fbackup=1e9. Steps=$steps dt=$dt dumps per run=$((steps/interval)) (~64 MiB each), no backups. Budget 2 GiB free=$free." >policy.txt
sha256sum job.sbatch revision.txt policy.txt *.py *.sh *.nml */effective.nml ic*/* ssp/* ramses_final3d "$build/artifacts.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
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
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=$dt
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
export RAR_QUMOND_SEQUENTIAL_SEED=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.015625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.015625
export RAR_STELLAR_BIRTH_LEDGER=1
export RAR_SINK_SITE_LEDGER=1
for mode in held early;do
    (
    cd "$mode"
    srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
        ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
    bash ../cooling.sh . 4
    grep -Fq 'Run completed' rank_0.log
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge' rank_*.log;then exit 1;fi
    shopt -s nullglob
    dumps=(output_*) backups=(backup_*)
    test "${#backups[@]}" = 0 && test "${#dumps[@]}" = "$((steps/interval))" || exit 1
    if ((steps==interval));then
        grep -Fxq 00001 output_00001/COMPLETE
        test -s output_00001/data_00001.h5
    fi
    )
done
sha256sum --strict --status -c inputs.sha256
sha256sum */rank_*.log */launcher.log >logs.sha256
if ((steps==interval));then
    sha256sum {held,early}/output_00001/{COMPLETE,data_00001.h5} >>logs.sha256
fi
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB measure.py "$steps" "$birth" "$scheme" >summary.json
sha256sum job.sbatch *.sh *.py *.nml revision.txt AUDITED staged.sha256 policy.txt inputs.sha256 logs.sha256 summary.json >artifacts.sha256
echo BIRTH_RELEASE_MEASURED > COMPLETE
