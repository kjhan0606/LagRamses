#!/bin/bash
#SBATCH --job-name=rar-l-replay
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/peak_morton_1791971
old=$base/runs/g434_sink_popiii_steps_1766912
rev=$1
root=$2
[[ $rev =~ ^[a-f0-9]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_l_replay_[a-zA-Z0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_l_replay.sbatch)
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
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 objects.sha256
 for k in NVAR=18 RAR_POPIII_L_MPI=1 HDF5=1 PHASE0_STELLAR_ENRICHMENT=1 RAR_POPIII=1 USE_FFTW=1 USE_CUDA=0 SNRT=0;do
     grep -Fxq "$k" build_options.txt
 done
 grep -F ' -o stellar_ramses_runtime.o' commands.txt | grep -Fq -- '-DRAR_POPIII')
(cd "$old"
 grep -Fxq SINK_TREE_POPIII_FOURSTEP_VERIFIED_NOT_PRODUCTION COMPLETE
 echo '68bd151e47d07c1a6786e25d1ab0023c781bd13ab2fe7e981dc9987039b72e60  inputs.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256)
ref=$base/runs/peak_l_p3r_AddKbgNh
(cd "$ref"
 grep -Fxq 'NATIVE_MPI_RESTART_MEASURED_ONLY' COMPLETE
 grep -Fxq 1792182 jobid.txt
 sha256sum --strict --status -c artifacts.sha256 logs.sha256 inputs.sha256)
cmp "$ref/continuous/ic_sink" trial/ic_sink
sed -e 's/^ noutput=3$/ noutput=1/' -e 's/^ aout=0.024,0.027,1.1$/ aout=1.1/' \
    -e 's/^ tout=1.0d100,1.0d100,1.0d100$/ tout=1.0d100/' "$ref/continuous/effective.nml" |cmp - trial/effective.nml
for name in ssp ic3 ic4;do ln -s "$old/$name" .;done
show tools/astra_check_cooling_logs.sh > cooling.sh
show tools/peak_l_replay.f90 > replay.f90
show tools/peak_l_replay.py > audit.py
show tools/peak_l_p3_audit.py > peak_l_p3_audit.py
for name in check_qumond_cosmo_step check_grafic_zoom_reader;do git -C "$repo" show "$rev:tests/$name.py" > "$name.py";done
git -C "$repo" show "$rev:patch/lagRamses/amr_index.h" > amr_index.h
cmp amr_index.h "$build/source/patch/lagRamses/amr_index.h"
sha256sum job.sbatch jobid.txt revision.txt staged.sha256 cooling.sh *.py replay.f90 amr_index.h build.sha256 \
    ssp/* ic{3,4}/ic_* trial/{effective.nml,ic_sink} "$old/inputs.sha256" "$ref"/{artifacts,logs}.sha256 "$build/artifacts.sha256" > inputs.sha256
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
# Compile only the wrapper, linking the original objects in their recorded order.
mpiifx -qopenmp -fpp -O1 -check bounds -traceback -I. -I"$build/source/bin" -c replay.f90 -o replay.o
mapfile -t commands < <(grep '^mpiifx .* -o ramses_final3d ' "$build/make.log")
test "${#commands[@]}" = 1
read -ra args <<<"${commands[0]}"
objects=()
libs=()
linked=0
for t in "${args[@]:2}";do
    if [[ $t == -o ]];then linked=1;continue;fi
    if [[ $linked == 1 ]];then test "$t" = ramses_final3d;linked=2;continue;fi
    if [[ $linked == 2 ]];then [[ $t == -L* || $t == -l* || $t == -Wl,-rpath,* ]];libs+=("$t");continue;fi
    [[ $t =~ ^[a-zA-Z0-9_.-]+\.o$ ]]
    grep -Fq "  source/bin/$t" "$build/objects.sha256"
    objects+=("$build/source/bin/$t")
done
test "$linked" = 2
mpiifx -qopenmp -Wl,--wrap=thermal_feedback_ replay.o "${objects[@]}" -o ramses_final3d "${libs[@]}"
sha256sum replay.o ramses_final3d >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
cd trial
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
for k in nstepmax=4 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    rar_adaptive_birth=.true. cooling=.true. metal=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    rt=.false. dust_mass_enabled=.false. create_sinks=.false. sink=.true. sink_AGN=.true. use_mond=.false.;do
    grep -Fxq " $k" effective.nml
done
echo "MPI8 reverse replay $PWD/effective.nml. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps, 2 GiB build/log budget. Free=$free" >policy.txt
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
     --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null
dumps=(output_[0-9]* backup_[0-9]*)
test "${#dumps[@]}" = 0
grep -Fq 'Sink IC loaded: added=1' rank_0.log
grep -Fq 'IC/namelist omega_b consistent' rank_0.log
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
cd "$root"
sha256sum --strict --status -c inputs.sha256
sha256sum trial/{rank_*.log,policy.txt} >logs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB audit.py "$ref/continuous" > summary.json
cp trial/effective.nml .
sha256sum job.sbatch revision.txt jobid.txt inputs.sha256 logs.sha256 summary.json effective.nml staged.sha256 >artifacts.sha256
echo REVERSE_REPLAY_VERIFIED > COMPLETE
