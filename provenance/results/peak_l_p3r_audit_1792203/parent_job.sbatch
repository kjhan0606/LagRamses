#!/bin/bash
#SBATCH --job-name=rar-l-p3-resume
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3r_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3r_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/peak_morton_${3:?}
old=$base/runs/g434_sink_popiii_steps_1766912
rev=$1
root=$2
[[ $rev =~ ^[a-f0-9]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_l_p3r_[a-zA-Z0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_l_p3r.sbatch)
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 8
cp "$0" job.sbatch
echo "$SLURM_JOB_ID" > jobid.txt
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c staged.sha256
(cd "$build"
 grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 grep -Fxq 057190887c8c7136747de8c7921b309fee187268 revision.txt
 cmp artifacts.sha256 "$root/build.sha256"
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 for k in NVAR=18 RAR_POPIII_L_MPI=1 HDF5=1 PHASE0_STELLAR_ENRICHMENT=1 RAR_POPIII=1 USE_FFTW=1 USE_CUDA=0 SNRT=0;do
     grep -Fxq "$k" build_options.txt
 done
 grep -F ' -o stellar_ramses_runtime.o' commands.txt | grep -Fq -- '-DRAR_POPIII')
(cd "$old"
 grep -Fxq SINK_TREE_POPIII_FOURSTEP_VERIFIED_NOT_PRODUCTION COMPLETE
 echo '68bd151e47d07c1a6786e25d1ab0023c781bd13ab2fe7e981dc9987039b72e60  inputs.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256)
cp "$build/source/bin/ramses_final3d" .
cmp "$old/r8_new/ic_sink" continuous/ic_sink
sed 's/^ nrestart=0$/ nrestart=1/' continuous/effective.nml |cmp - resume/effective.nml
sed -e 's/^ sink_AGN=.false.$/ sink_AGN=.true./' -e 's/^ noutput=1$/ noutput=3/' \
    -e 's/^ aout=1.1$/ aout=0.024,0.027,1.1/' -e 's/^ tout=1.0d100$/ tout=1.0d100,1.0d100,1.0d100/' \
    -e "/^ outformat=/i\ informat='hdf5'\n match_aout=.false." "$old/r8_new/effective.nml" |cmp - continuous/effective.nml
for name in ssp ic3 ic4;do ln -s "$old/$name" .;done
show tools/astra_check_cooling_logs.sh > cooling.sh
show tools/g434_popiii_restart_compare.py > compare.py
sha256sum job.sbatch jobid.txt revision.txt staged.sha256 ramses_final3d cooling.sh compare.py build.sha256 \
    ssp/* ic{3,4}/ic_* {continuous,resume}/effective.nml continuous/ic_sink "$old/inputs.sha256" "$build/artifacts.sha256" > inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_SINK_POSITION_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
shopt -s nullglob
for mode in continuous resume; do
    cd "$root"
    sha256sum --strict --status -c inputs.sha256
    cd "$mode"
    free=$(df -B1 --output=avail .|tail -1)
    test "$free" -gt 4294967296
    for k in nstepmax=4 noutput=3 aout=0.024,0.027,1.1 tout=1.0d100,1.0d100,1.0d100 foutput=1000000000 fbackup=1000000000 \
        rar_adaptive_birth=.true. cooling=.true. metal=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
        rt=.false. dust_mass_enabled=.false. create_sinks=.false. sink=.true. use_mond=.false.;do
        grep -Fxq " $k" effective.nml
    done
    if [[ $mode == resume ]];then
        mkdir output_00001
        cp ../continuous/output_00001/{COMPLETE,data_00001.h5} output_00001/
        chmod 400 output_00001/{COMPLETE,data_00001.h5}
        sha256sum output_00001/{COMPLETE,data_00001.h5} > checkpoint.sha256
    fi
    echo "Synthetic CDM+gas MPI8 $PWD/effective.nml. noutput=3 aout=.024,.027,1.1 tout=3*1e100 foutput=fbackup=1e9. Two reference, one restart, one copy. Allow 128 MiB each, total 512 MiB plus 2 GiB log budget. Free=$free" |tee policy.txt
    srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
         --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null
    dumps=(output_[0-9]* backup_[0-9]*)
    test "${#dumps[@]}" = 2
    for id in 00001 00002;do
        grep -Fxq "$id" output_$id/COMPLETE
        test -s output_$id/data_$id.h5
        test "$(stat -c %s output_$id/data_$id.h5)" -le 134217728
    done
    if [[ $mode == resume ]];then
        sha256sum --strict --status -c checkpoint.sha256
        for tag in STELLAR_SOURCE_RESTART_IDENTITY_PASS RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1 'saved Hilbert ownership';do
            grep -Fq "$tag" rank_0.log
        done
    else
        grep -Fq 'Sink IC loaded: added=1' rank_0.log
        grep -Fq 'IC/namelist omega_b consistent' rank_0.log
    fi
    bash ../cooling.sh . 8
    for f in rank_*.log;do
        if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|neg_cells= *[1-9]' "$f";then exit 1;fi
    done
    for tag in 'FFTW3 CPU direct Poisson solver enabled' \
        'FFT direct solve DONE' 'RAR_SINK_TREE_APPEND_REBUILD_V1' 'Run completed';do
        grep -Fq "$tag" rank_0.log
    done
    grep -Eq 'Main step= *4 ' rank_0.log
    grep -Fq RAR_POPIII_V1 rank_*.log
    grep -Fq RAR_POPIII_ID_V1 rank_*.log
done
cd "$root"
sha256sum --strict --status -c inputs.sha256
sha256sum {continuous,resume}/{rank_*.log,policy.txt,output_*/COMPLETE,output_*/*.h5} > logs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB compare.py {continuous,resume}/output_00002/data_00002.h5 > comparison.json
sha256sum job.sbatch revision.txt jobid.txt inputs.sha256 logs.sha256 comparison.json > artifacts.sha256
echo NATIVE_MPI_RESTART_MEASURED_ONLY > COMPLETE
