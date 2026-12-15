#!/bin/bash
#SBATCH --job-name=rar-g480-sync
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_sync_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_sync_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/dmo_g480_l11_1758457
build=$base/builds/g480_reader_${2:?Build job}
rev=${1:?revision}
[[ "$2" =~ ^[0-9]+$ ]]
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_sync.sbatch")
test "$SLURM_NTASKS" = 8
grep -Fxq G480_SYNC_BUILD_ONLY "$build/COMPLETE"
grep -Fxq G480_DMO_IC_VERIFIED "$ic/COMPLETE"
grep -Fxq census=1 "$build/revisions.txt"
grep -Fxq source=9caad93707e30ecb12ce3e29449a0a46832f3b20 "$build/revisions.txt"
grep -Fxq runner=bcac3ae600f61e93a508558464eebdcef70dcce6 "$build/revisions.txt"
grep -Fxq 48276dacd9802f940cf23820d8374e88439b2c6f "$ic/revision.txt"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 8589934592
root=$base/runs/g480_sync_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf 'runner=%s\nbuild=%s\n' "$rev" "$2" > revision.txt
cp "$0" job.sbatch
(cd "$build"; sha256sum -c --status artifacts.sha256)
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$build/source/patch/lagRamses/amr_step.jaehyun.f90"
grep -Fxq series=1 "$build/revisions.txt"
prior=$base/runs/g480_force_l11_1759063
grep -Fxq G480_INITIAL_FORCE_ONLY "$prior/COMPLETE"
(cd "$prior"; sha256sum -c --status artifacts.sha256 inputs.sha256)
baseline=$base/runs/g480_series_1759522
grep -Fxq G480_FORCE_SERIES "$baseline/COMPLETE"
(cd "$baseline"; sha256sum -c --status artifacts.sha256 inputs.sha256 series.sha256)
sha256sum "$baseline/series.sha256" "$baseline/artifacts.sha256" "$prior/forces.bin" > parents.sha256
sha256sum "$build/artifacts.sha256" "$ic/inputs.sha256" "$ic/artifacts.sha256" >> parents.sha256
cp "$build/ramses_final3d" .
cmp "$build/ramses_final3d" ramses_final3d
tools=provenance/tools
ref=provenance/results
git -C "$repo" archive "$rev" "$tools" "$ref/g480_reader_1758652" "$ref/g480_evolve_1758757" "$ref/g480_members_1758840" "$ref/g480_reader_1758575/target.xyz" | tar -xf -
for i in 8 9 10 11; do ln -s "$ic/ics/level_$(printf '%03d' "$i")" "ic$i"; done
printf 'Group 480 L11 z49 DMO short evolution. nstepmax=12 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. No scheduled dumps or backups, expected 0 bytes. 13 block force samples 195020904 bytes and 13 velocity updates 117012584 bytes. free_bytes=%s\n%s/effective.nml\n' "$free" "$root" > storage.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_evolve.py" prepare "$ic"
cmp effective.nml "$ref/g480_evolve_1758757/effective.nml"
cat storage.txt effective.nml
sha256sum target.xyz ramses_final3d effective.nml revision.txt job.sbatch parents.sha256 storage.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_evolve.py" analyze
sha256sum -c --status inputs.sha256 parents.sha256
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_series.py" "$prior/forces.bin"
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_sync.py" "$baseline"
sha256sum kicks_*.bin sync.csv > velocity.sha256
sha256sum forces_*.bin > series.sha256
sha256sum velocity.sha256 inputs.sha256 run.log evolution.json series.sha256 epochs.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G480_SYNC_VERIFIED > COMPLETE
