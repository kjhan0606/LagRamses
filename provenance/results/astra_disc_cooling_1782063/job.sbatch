#!/bin/bash
#SBATCH --job-name=rar-disc-cool-cell
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_disc_cooling_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_disc_cooling_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_disc_cooling.sbatch")
build=$base/builds/peak_dual_birth_1781639
prior=$base/runs/peak_disc_cdm_1781769
root=$base/runs/astra_disc_cooling_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "Failed at line $LINENO" >&2' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
(cd "$build"
 echo '15f56aea6e4febb95dca0c1ef62cf95086e646e658b3b9f86594470393f1199d  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 objects.sha256
 for f in cooling_module cooling_fine.kjhan;do
    cmp source/patch/cuRamses/$f.f90 <(git -C "$repo" show "$(cat revision.txt):patch/cuRamses/$f.f90")
 done)
(cd "$prior"
 echo '1115a1d6d851a5193ce8ea8f25251bf21e906c9ac2e30949ca07593b7f1ed890  inputs.sha256'|sha256sum --strict --status -c -
 echo 'e539b430f9cc8c6ae3ae778c93a64f8400cc54eabba9c5d340e22ea5de92106d  ic.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256 ic.sha256)
cmp "$prior/ramses_final3d" "$build/source/bin/ramses_final3d"
git -C "$repo" show "$rev:provenance/tools/astra_disc_cooling.f90" > replay.f90
git -C "$repo" show "$rev:provenance/tools/astra_disc_cooling.py" > run.py
mkdir on
ln -s "$prior/ic3" .
sed 's/^ foutput=3$/ foutput=1000000000/' "$prior/on/effective.nml" > on/effective.nml
for key in nrestart=0 nstepmax=4 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    hydro=.true. pic=.true. cosmo=.true. abort_on_mg_nonconvergence=.true. use_mond=.false. use_fftw=.true. \
    cooling=.true. cooling_method="'original'" cooling_varmax=256. metal=.false. haardt_madau=.true. eps_star=0. \
    sink=.false. rt=.false. dust_mass_enabled=.false. pressure_fix=.false.;do
    grep -Fxq " $key" on/effective.nml
done
echo "Replay of the small 1781769 failure, original timestep, $root/on/effective.nml. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero snapshots or backups. Budget 1 GiB with at least 2 GiB available." > policy.txt
sha256sum revision.txt job.sbatch replay.f90 run.py policy.txt on/effective.nml ic3/* "$build"/{artifacts.sha256,objects.sha256,source/bin/cooling_module.o} "$prior"/{inputs.sha256,ic.sha256,on/run.log} > inputs.sha256
ln -s "$build"/source/bin/*.o .
cp "$build"/source/bin/*.mod .
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1
for key in ${!RAR_@};do unset "$key";done
for f in context.o capture.o replay.o;do test ! -e "$f";done
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB run.py compile > build.log 2>&1
(cd on
 rc=0
 srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ../capture effective.nml </dev/null > run.log 2>&1 || rc=$?
 echo "$rc" > srun.status
 grep -Fq 'Too many iterations in solve_cooling' run.log
 test -s cell.bin
 test -z "$(find . -maxdepth 1 \( -name 'backup_*' -o -name 'output_*' \) -print -quit)")
"$py" -IsB run.py check > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . |cut -f1)" -lt 1073741824
sha256sum inputs.sha256 build.log commands.txt capture.f90 context.f90 replay capture on/{srun.status,run.log,cell.bin,failure.txt} cell_*.log summary.json > artifacts.sha256
echo CAPTURE_AND_FIXED_TABLE_REPLAY_VERIFIED > COMPLETE
