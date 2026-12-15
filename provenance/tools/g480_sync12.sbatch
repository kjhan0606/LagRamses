#!/bin/bash
#SBATCH --job-name=rar-g480-sync12
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_sync12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_sync12_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/dmo_g480_l12_1758504
build=$base/builds/g480_reader_${2:?Build job}
rev=${1:?revision}
[[ "$2" =~ ^[0-9]+$ ]]
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_sync12.sbatch")
test "$SLURM_NTASKS" = 8
grep -Fxq G480_SYNC_BUILD_ONLY "$build/COMPLETE"
grep -Fxq G480_DMO_IC_VERIFIED "$ic/COMPLETE"
grep -Fxq census=1 "$build/revisions.txt"
grep -Fxq source=9caad93707e30ecb12ce3e29449a0a46832f3b20 "$build/revisions.txt"
grep -Fxq runner=bcac3ae600f61e93a508558464eebdcef70dcce6 "$build/revisions.txt"
grep -Fxq bd4c88be2ad0f79a12f4dd71e6a82a08fc1d4822 "$ic/revision.txt"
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
prior=$base/runs/g480_force_l12_1759091
grep -Fxq G480_INITIAL_FORCE_ONLY "$prior/COMPLETE"
(cd "$prior"; sha256sum -c --status artifacts.sha256 inputs.sha256)
ctrl=$base/runs/g480_read12_1758889
low=$base/runs/g480_sync_1760786
baseline=$base/runs/g480_series_1759575
grep -Fxq G480_FORCE_SERIES "$baseline/COMPLETE"
(cd "$baseline"; sha256sum -c --status inputs.sha256 artifacts.sha256 series.sha256)
(cd "$low"; sha256sum -c --status velocity.sha256)
grep -Fxq G480_L12_READER_ONLY "$ctrl/COMPLETE"
grep -Fxq G480_SYNC_VERIFIED "$low/COMPLETE"
(cd "$ctrl"; sha256sum -c --status inputs.sha256 artifacts.sha256)
(cd "$low"; sha256sum -c --status inputs.sha256 artifacts.sha256 series.sha256)
cmp "$build/ramses_final3d" "$low/ramses_final3d"
sha256sum "$baseline/artifacts.sha256" "$baseline/series.sha256" "$prior/forces.bin" "$ctrl/artifacts.sha256" "$low/artifacts.sha256" > parents.sha256
sha256sum "$build/artifacts.sha256" "$ic/inputs.sha256" "$ic/artifacts.sha256" >> parents.sha256
cp "$build/ramses_final3d" .
cmp "$build/ramses_final3d" ramses_final3d
tools=provenance/tools
ref=provenance/results
git -C "$repo" archive "$rev" "$tools" "$ref/g480_reader_1758652" "$ref/g480_evolve_1758757" "$ref/g480_members_1758840" "$ref/g480_reader_1758575/target.xyz" | tar -xf -
for i in 8 9 10 11 12; do ln -s "$ic/ics/level_$(printf '%03d' "$i")" "ic$i"; done
printf 'Group 480 L12 z49 DMO short evolution. nstepmax=12 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. No scheduled dumps or backups, expected 0 bytes. 13 block force samples 195020904 bytes and 13 velocity updates 117012584 bytes. free_bytes=%s\n%s/effective.nml\n' "$free" "$root" > storage.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_series12.py" prepare "$ic" "$ctrl"
cmp effective.nml "$baseline/effective.nml"
cmp target.xyz "$low/target.xyz"
cat storage.txt effective.nml
sha256sum target.xyz ramses_final3d effective.nml revision.txt job.sbatch parents.sha256 storage.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
sha256sum -c --status inputs.sha256 parents.sha256
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_series12.py" analyze "$ctrl" "$prior/forces.bin"
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_sync.py" "$baseline" 12
sha256sum kicks_*.bin sync.csv > velocity.sha256
sha256sum forces_*.bin > series.sha256
sha256sum velocity.sha256 inputs.sha256 run.log evolution.json series.sha256 epochs.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G480_SYNC_VERIFIED > COMPLETE
