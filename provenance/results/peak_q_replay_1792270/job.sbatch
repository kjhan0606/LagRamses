#!/bin/bash
#SBATCH --job-name=rar-q-replay
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/peak_morton_1791791
ref=$base/runs/peak_qmpi_1791797
rev=$1
root=$2
[[ $rev =~ ^[a-f0-9]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_q_replay_[a-zA-Z0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_q_replay.sbatch)
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 4
cp "$0" job.sbatch
echo "$SLURM_JOB_ID" > jobid.txt
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c staged.sha256
(cd "$build"
 grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 grep -Fxq 4fad70a779cbb8e7b04d5675a00556b0ed0af51e revision.txt
 cmp artifacts.sha256 "$root/build.sha256"
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 objects.sha256
 for k in NVAR=19 RAR_POPIII_Q_MPI=1 QUMOND_CHEB8=1 HDF5=1 PHASE0_STELLAR_ENRICHMENT=1 RAR_POPIII=1 USE_FFTW=1 USE_CUDA=0 SNRT=0;do
     grep -Fxq "$k" build_options.txt
 done
 grep -F ' -o stellar_ramses_runtime.o' commands.txt | grep -Fq -- '-DRAR_POPIII')
(cd "$ref"
 grep -Fxq QUMOND_MPI_POP_EVOLVED COMPLETE
 grep -Fxq 53e05b0040d03ad867ba1b11babb01981bc95628 revision.txt
 sha256sum --strict --status -c artifacts.sha256 logs.sha256 inputs.sha256 initial.sha256)
sed 's/^ foutput=200$/ foutput=1000000000/' "$ref/resume/effective.nml" |cmp - trial/effective.nml
for name in ssp ic3 ic4 ic5;do ln -s "$ref/$name" .;done
mkdir trial/output_00001
cp "$ref/continuous/output_00001"/{COMPLETE,data_00001.h5} trial/output_00001/
grep -Fxq 00001 trial/output_00001/COMPLETE
echo '25b90c45097a64feba094575da21feb69f1afe4135ade9342682459de576ad08  trial/output_00001/data_00001.h5' |sha256sum --strict --status -c -
show tools/astra_check_cooling_logs.sh > cooling.sh
show tools/peak_l_replay.f90 > replay.f90
show tools/peak_l_replay.py > audit.py
show tools/peak_l_p3_audit.py > peak_l_p3_audit.py
for name in check_qumond_cosmo_step check_grafic_zoom_reader;do git -C "$repo" show "$rev:tests/$name.py" > "$name.py";done
git -C "$repo" show "$rev:patch/lagRamses/amr_index.h" > amr_index.h
cmp amr_index.h "$build/source/patch/lagRamses/amr_index.h"
sha256sum job.sbatch jobid.txt revision.txt staged.sha256 cooling.sh *.py replay.f90 amr_index.h build.sha256 \
    ssp/* ic{3,4,5}/ic_* trial/effective.nml trial/output_00001/* "$ref"/{artifacts,logs}.sha256 "$build/artifacts.sha256" > inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
dt=0.0025
export OMP_THREAD_LIMIT=1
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
export RAR_RETURN_AUDIT_FROM=190 RAR_STELLAR_LOWZ_TABLE_FLOOR=1 RAR_HDF5_PRESERVE_HILBERT=1
export RAR_SINK_SITE_LEDGER=1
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
for k in nstepmax=200 nrestart=1 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    rar_composite_birth=.true. cooling=.true. metal=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    rt=.false. dust_mass_enabled=.false. create_sinks=.true. sink=.true. sink_AGN=.true. use_mond=.true.;do
    grep -Fxq " $k" effective.nml
done
echo "MPI4 replay $PWD/effective.nml. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. One copy, no new outputs. 2 GiB budget. Free=$free" >policy.txt
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
     --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null
dumps=(output_[0-9]* backup_[0-9]*)
test "${#dumps[@]}" = 1
test "${dumps[0]}" = output_00001
bash ../cooling.sh . 4
for marker in 'Run completed' RAR_EARLY_GAS_REFINE RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1 \
    STELLAR_SOURCE_RESTART_IDENTITY_PASS RAR_QUMOND_RESTART_CLOCK_V1 RAR_RETURN_WIDE_V1;do
    grep -Fq "$marker" rank_0.log
done
grep -Fq RAR_RETURN_SSP_V1 rank_*.log
if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=' rank_*.log;then exit 1;fi
cd "$root"
sha256sum --strict --status -c inputs.sha256
sha256sum trial/{rank_*.log,policy.txt} >logs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB audit.py "$ref/resume" q > summary.json
cp trial/effective.nml .
sha256sum job.sbatch revision.txt jobid.txt inputs.sha256 logs.sha256 summary.json effective.nml staged.sha256 >artifacts.sha256
echo REVERSE_REPLAY_VERIFIED > COMPLETE
