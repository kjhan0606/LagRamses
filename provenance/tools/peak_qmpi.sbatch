#!/bin/bash
#SBATCH --job-name=rar-qmpi-p3
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qmpi.sbatch")
build_id=1791726
epoch=0.020304
mode_arg=${2:-original}
if [[ $mode_arg == lowz ]];then build_id=1791767;epoch=0.020312;fi
if [[ $mode_arg == precision ]];then
    build_id=1791791
    mode_arg=lowz
    epoch=0.020312
fi
if [[ $mode_arg == recover ]];then
    build_id=1791780
    mode_arg=lowz
    epoch=0.020312
fi
build=$base/builds/peak_morton_$build_id
prior=$base/runs/peak_pop_fresh_1791712
root=$base/runs/peak_qmpi_$SLURM_JOB_ID
cd "$root"
test "$SLURM_NTASKS" = 4
grep -Fxq "$SLURM_JOB_ID $rev" AUDITED
mkdir claimed
trap 'echo "Failure on line $LINENO" >"$root/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum --strict --status -c staged.sha256
git -C "$repo" show "$rev:provenance/tools/peak_qmpi.sh" >deck.sh
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" >cooling.sh
git -C "$repo" show "$rev:provenance/results/peak_qpp_identity_1791627/summary.json" >sources.json
git -C "$repo" show "$rev:provenance/results/peak_birth_release_1791564/early.nml" >base.nml


modes=(continuous resume)
if [[ ${2:-original} == recover ]];then
    old=$base/runs/peak_qmpi_1791776
    (cd "$old"
     grep -Fxq c74927c41f8f7f45743058f96cd686e34e0c9e5c revision.txt
     cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qmpi.sbatch")
     grep -Fxq 'case=lowz build=1791767' policy.txt
     grep -Fq 'Phase 0 startup preflight failed:          192' resume/rank_2.log
     grep -Fq 'Run completed' continuous/rank_0.log
     grep -Fxq 00002 continuous/output_00002/COMPLETE
     grep -Fxq '78c4ee0f63d18b015cb8d20dd088136718b348f7cc24c2177fa31bff75ea0b7c  continuous/output_00001/data_00001.h5' initial.sha256
     sha256sum --strict --status -c inputs.sha256 initial.sha256 staged.sha256)
    ln -s "$old/continuous" .
    cp "$old/initial.sha256" .
    sha256sum "$old"/{inputs.sha256,revision.txt,resume/rank_2.log,continuous/rank_*.log,continuous/output_00002/data_00002.h5} >prior.sha256
    modes=(resume)
fi
for mode in continuous resume;do bash deck.sh "$mode" "$mode_arg" <base.nml |cmp - "$mode/effective.nml";done
cmp "$prior/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_pop_fresh_1791712/inputs.sha256")
(cd "$prior";grep -Fxq QUMOND_PRIMORDIAL_MEASURED COMPLETE;sha256sum --strict --status -c inputs.sha256)
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;grep -Fxq QUMOND_CHEB8=1 build_options.txt
 grep -Fxq RAR_POPIII_Q_MPI=1 build_options.txt;grep -Fxq RAR_POPIII=1 build_options.txt;grep -Fxq NVAR=19 build_options.txt
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qmpi_build_$build_id/build.sha256")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
ln -s "$prior/ssp" .
case ${2:-original} in
    original) ln -s "$prior"/{ic3,ic4,ic5} . ;;
    recover) ln -s "$old"/{ic3,ic4,ic5} .;cp "$old"/{center.txt,center.py} . ;;
    centered|lowz|precision)
        git -C "$repo" show "$rev:provenance/tools/peak_qmpi_center.py" >center.py
        OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -IsB center.py "$prior" >center.txt ;;
    *) exit 2 ;;
esac
cp "$build/source/bin/ramses_final3d" .
for mode in continuous resume;do cp "$mode/effective.nml" "$mode.nml";done
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
if [[ ${2:-original} == recover ]];then
    echo "z49 $root/resume/effective.nml from 1791776 step 197 to 200. noutput=1 aout=1.1 tout=1e100 foutput=200 fbackup=1e9. One dump (~43 MiB), no backups. Budget 2 GiB free=$free." >policy.txt
else
    echo "z49 $root/{continuous,resume}/effective.nml continuous noutput=2 aout=$epoch,1.1 resume noutput=1 aout=1.1 tout=1e100 foutput=200 fbackup=1e9. Steps=200 dt=.0025 three dumps (~64 MiB each), no backups. Budget 2 GiB free=$free." >policy.txt
fi
echo "case=$mode_arg build=$build_id" >>policy.txt
sha256sum job.sbatch revision.txt policy.txt *.sh *.nml */effective.nml sources.json ic*/* ssp/* ramses_final3d "$build/artifacts.sha256" >inputs.sha256
dt=0.0025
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
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
if [[ ${2:-original} == precision ]];then export RAR_RETURN_AUDIT_FROM=190;fi
if [[ $mode_arg == lowz ]];then
    export RAR_STELLAR_LOWZ_TABLE_FLOOR=1
    cmp center.txt "$base/runs/peak_qmpi_1791755/center.txt"
    grep '  ic[345]/ic_' "$base/runs/peak_qmpi_1791755/inputs.sha256" |sha256sum --strict --status -c -
fi
export RAR_SINK_SITE_LEDGER=1
for mode in "${modes[@]}";do
    (
    cd "$mode"
    if [[ $mode == resume ]];then
        ln -s ../continuous/output_00001 .
        export RAR_HDF5_PRESERVE_HILBERT=1
    fi
    srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
        ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
    bash ../cooling.sh . 4
    for marker in 'Run completed' RAR_EARLY_GAS_REFINE RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1;do grep -Fq "$marker" rank_0.log;done
    if [[ $mode == resume ]];then grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log;fi
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=' rank_*.log;then exit 1;fi
    shopt -s nullglob
    dumps=(output_*) backups=(backup_*)
    test "${#backups[@]}" = 0;test "${#dumps[@]}" = 2
    for n in 00001 00002;do grep -Fxq "$n" output_$n/COMPLETE;test -s output_$n/data_$n.h5;done
    )
    if [[ $mode == continuous ]];then sha256sum continuous/output_00001/data_00001.h5 >initial.sha256;fi
done
sha256sum --strict --status -c inputs.sha256 initial.sha256
sha256sum */rank_*.log */launcher.log */output_00002/{COMPLETE,data_00002.h5} >logs.sha256
grep -Fq RAR_QUMOND_RESTART_CLOCK_V1 resume/rank_0.log
if [[ ${2:-original} == precision ]];then
    for mode in continuous resume;do
        grep -Fq RAR_RETURN_WIDE_V1 "$mode/rank_0.log"
        grep -Fq RAR_RETURN_SSP_V1 "$mode"/rank_*.log
    done
fi
for mode in continuous resume;do grep -Fq RAR_POPIII_ID_V1 "$mode"/rank_*.log;done
sha256sum job.sbatch *.sh *.nml revision.txt AUDITED staged.sha256 policy.txt inputs.sha256 logs.sha256 initial.sha256 sources.json >artifacts.sha256
if [[ -f center.py ]];then sha256sum center.py center.txt >>artifacts.sha256;fi
if [[ -f prior.sha256 ]];then
    sha256sum --strict --status -c prior.sha256
    sha256sum prior.sha256 >>artifacts.sha256
fi
echo QUMOND_MPI_POP_EVOLVED >COMPLETE
