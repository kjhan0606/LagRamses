#!/bin/bash
#SBATCH --job-name=rar-l-p3-agn
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/peak_morton_1791684
old=$base/runs/g434_sink_popiii_steps_1766912
rev=$1
root=$2
[[ $rev =~ ^[a-f0-9]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_l_p3_[a-zA-Z0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_l_p3.sbatch)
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
 grep -Fxq 7089b7ce7b2c34a79a75c72d45deb4ad13def8a9 revision.txt
 cmp artifacts.sha256 <(show results/peak_energy_build_1791684/1791684_artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 for k in NVAR=18 HDF5=1 PHASE0_STELLAR_ENRICHMENT=1 RAR_POPIII=1 USE_FFTW=1 USE_CUDA=0 SNRT=0;do
     grep -Fxq "$k" build_options.txt
 done
 grep -F ' -o stellar_ramses_runtime.o' commands.txt | grep -Fq -- '-DRAR_POPIII')
(cd "$old"
 grep -Fxq SINK_TREE_POPIII_FOURSTEP_VERIFIED_NOT_PRODUCTION COMPLETE
 echo '68bd151e47d07c1a6786e25d1ab0023c781bd13ab2fe7e981dc9987039b72e60  inputs.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256)
cp "$build/source/bin/ramses_final3d" .
cmp "$old/r8_new/effective.nml" off/effective.nml
sed 's/^ sink_AGN=.false.$/ sink_AGN=.true./' off/effective.nml |cmp - on/effective.nml
for mode in off on;do cmp "$old/r8_new/ic_sink" "$mode/ic_sink";done
for name in ssp ic3 ic4;do ln -s "$old/$name" .;done
show tools/astra_check_cooling_logs.sh > cooling.sh
show tools/g434_sink_tree_summary.py > tree.py
sha256sum job.sbatch jobid.txt revision.txt staged.sha256 ramses_final3d cooling.sh tree.py \
    ssp/* ic{3,4}/ic_* {off,on}/{effective.nml,ic_sink} "$old/inputs.sha256" "$build/artifacts.sha256" > inputs.sha256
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
for mode in off on; do
    cd "$root"
    sha256sum --strict --status -c inputs.sha256
    cd "$mode"
    free=$(df -B1 --output=avail .|tail -1)
    test "$free" -gt 4294967296
    for k in nstepmax=4 nrestart=0 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        rar_adaptive_birth=.true. cooling=.true. metal=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
        rt=.false. dust_mass_enabled=.false. create_sinks=.false. sink=.true. use_mond=.false.;do
        grep -Fxq " $k" effective.nml
    done
    echo "Synthetic z49 CDM+gas feedback $PWD/effective.nml sink_AGN=$mode. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero new snapshots or backups. Combined log budget 2 GiB free=$free" | tee policy.txt
    srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
         --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null
    dumps=(output_[0-9]* backup_[0-9]*)
    test "${#dumps[@]}" = 0
    bash ../cooling.sh . 8
    for f in rank_*.log;do
        if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|neg_cells= *[1-9]' "$f";then exit 1;fi
    done
    for tag in 'Sink IC loaded: added=1' 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' \
        'FFT direct solve DONE' 'RAR_SINK_TREE_APPEND_REBUILD_V1' 'Run completed';do
        grep -Fq "$tag" rank_0.log
    done
    grep -Eq 'Main step= *4 ' rank_0.log
    grep -Fq RAR_POPIII_V1 rank_*.log
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB ../tree.py . --ranks 8 > tree.json
done
cd "$root"
sha256sum --strict --status -c inputs.sha256
sha256sum {off,on}/{rank_*.log,policy.txt,sink_tree_audit_rank*.txt,tree.json} > logs.sha256
sha256sum job.sbatch revision.txt jobid.txt inputs.sha256 logs.sha256 > artifacts.sha256
echo LCDM_P3_MPI_LOGS_ONLY > COMPLETE
