#!/bin/bash
#SBATCH --job-name=rar-seq-seed-mpi
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_sequential_seed_run_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_sequential_seed_run_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
build=$base/builds/astra_sequential_seed_build_$2
prior=$base/runs/peak_dual_restart_1776598
root=$base/runs/astra_sequential_seed_run_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_sequential_seed_run.sbatch")
mkdir "$root";cd "$root"
trap 'echo "Failed at line $LINENO" >&2' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$SLURM_NTASKS" = 4
cmp "$prior/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_dual_restart_1776598/inputs.sha256")
(cd "$prior";grep -Fxq DUAL_BIRTH_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256)
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;grep -Fxq QUMOND_CHEB8=1 build_options.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for src in poisson_commons qumond_composite_runtime sink_particle.kjhan;do
    cmp "$build/source/patch/lagRamses/$src.f90" <(git -C "$repo" show "$rev:patch/lagRamses/$src.f90")
done
ln -s "$prior"/{ssp,ic3,ic4,ic5} .
cp "$build/source/bin/ramses_final3d" .
git -C "$repo" archive "$rev" -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py |tar xf -
for f in astra_sequential_seed_check astra_sequential_seed_restart;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
for mode in continuous resume serial capacity;do
    mkdir "$mode"
    template=continuous
    if [[ "$mode" == resume ]];then template=resume;fi
    sed 's/^ nstepmax=9$/ nstepmax=8/;s/^ r_gal=4000\.$/ r_gal=800./' "$prior/$template/effective.nml" > "$mode/effective.nml"
    interval=4;restart=0;capacity=8
    case "$mode" in
        resume) interval=8;restart=1 ;;
        serial|capacity)
            interval=1000000000
            sed -i 's/^ foutput=4$/ foutput=1000000000/' "$mode/effective.nml"
            if [[ "$mode" == capacity ]];then
                capacity=1
                sed -i 's/^ nsinkmax=8$/ nsinkmax=1/' "$mode/effective.nml"
            fi ;;
    esac
    for k in nstepmax=8 nrestart=$restart noutput=1 aout=1.1 tout=1.0d100 foutput=$interval fbackup=1000000000 \
        nsubcycle=10*1 levelmin=3 levelmax=10 use_mond=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
        rar_composite_birth=.true. rar_birth_level=5 rar_birth_cut=0.5 cooling=.true. metal=.true. eps_star=0.3 \
        sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. nsinkmax=$capacity bondi=.true. Mseed=1.d5 r_gal=800. \
        rt=.false. dust_mass_enabled=.false. pressure_fix=.false. hydro=.true.; do
        grep -Fxq " $k" "$mode/effective.nml"
    done
done
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 8589934592
echo "Small L3-5 IC fixture, level cap 10. $root/{continuous,resume,serial,capacity}/effective.nml noutput=1 aout=1.1 tout=1e100 fbackup=1e9. foutput=4,8,1e9,1e9. Three HDF5 dumps (steps 4 and 8, restarted 8), about 52 MiB each, zero backups. Total incl logs 4 GiB budget, free $free." > policy.txt
sha256sum job.sbatch revision.txt policy.txt tests/*.py *.py */effective.nml ic*/* ssp/* ramses_final3d "$build/artifacts.sha256" > inputs.sha256
py=/home/kjhan/miniconda3/bin/python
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
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
export RAR_QUMOND_SEQUENTIAL_SEED=1
for mode in continuous resume serial capacity;do
    (
    cd "$mode"
    ranks=4; dumps=0
    case "$mode" in
        continuous) dumps=2 ;;
        resume)
            ln -s ../continuous/output_00001 .
            export RAR_HDF5_PRESERVE_HILBERT=1
            dumps=1 ;;
        serial) ranks=1 ;;
    esac
    rc=0
    srun --mpi=pmi2 --ntasks="$ranks" --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
        ../ramses_final3d effective.nml </dev/null > launcher.log 2>&1 || rc=$?
    git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$ranks"
    test "$(find . -maxdepth 1 -type d -name 'backup_*'|wc -l)" = 0
    test "$(find . -maxdepth 1 -type d -name 'output_*'|wc -l)" = "$dumps"
    if [[ $mode == capacity ]];then
        test "$rc" -ne 0
        grep -Eq 'Invalid sequential sink count or capacity +1 +1 +1' rank_*.log
        if grep -Fq 'Run completed' rank_*.log; then exit 1;fi
    else
        test "$rc" = 0
        grep -Fq 'Run completed' rank_0.log
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge' rank_*.log;then exit 1;fi
        if (( dumps>0 ));then
            grep -Fxq 00001 output_00001/COMPLETE
            grep -Fxq 00002 output_00002/COMPLETE
        fi
    fi
    )
done
sha256sum continuous/output_*/data*.h5 resume/output_00002/data*.h5 */rank_*.log > full.sha256
env -u LD_LIBRARY_PATH "$py" -IsB astra_sequential_seed_check.py > summary.json
env -u LD_LIBRARY_PATH "$py" -IsB astra_sequential_seed_restart.py > restart.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 4294967296
sha256sum inputs.sha256 full.sha256 revision.txt policy.txt job.sbatch */effective.nml summary.json restart.json > artifacts.sha256
echo SEQUENTIAL_SEED_RESTART_VERIFIED > COMPLETE
