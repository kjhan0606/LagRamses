#!/bin/bash
#SBATCH --job-name=rar-g480-check
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_checkpoint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_checkpoint_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_checkpoint.sbatch")
test "$SLURM_NTASKS" = 8
grep -Fxq G480_DEEP_BUILD_ONLY "$build/COMPLETE"
grep -Fxq G480_DMO_IC_VERIFIED "$ic/COMPLETE"
grep -Fxq census=1 "$build/revisions.txt"
grep -Fxq source=9caad93707e30ecb12ce3e29449a0a46832f3b20 "$build/revisions.txt"
grep -Fxq runner=60bbacf989a373d5f98794edd7aa41bd2046df39 "$build/revisions.txt"
grep -Fxq 48276dacd9802f940cf23820d8374e88439b2c6f "$ic/revision.txt"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 21474836480
export G480_TOLERANCE=${3:-baseline}
case "$G480_TOLERANCE" in
    baseline) label=checkpoint ;;
    tight) label=tight ;;
    *) exit 2 ;;
esac
root=$base/runs/g480_${label}_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf 'runner=%s\nbuild=%s\n' "$rev" "$2" > revision.txt
cp "$0" job.sbatch
(cd "$build"; sha256sum -c --status artifacts.sha256)
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$build/source/patch/lagRamses/amr_step.jaehyun.f90"
grep -aFq G480_IC_TOP "$build/ramses_final3d"
prior=$base/runs/g480_deep_1760820
grep -Fxq G480_DEEP_PREFLIGHT "$prior/COMPLETE"
(cd "$prior"; sha256sum -c --status inputs.sha256 artifacts.sha256)
cmp "$prior/ramses_final3d" "$build/ramses_final3d"
sha256sum "$prior/artifacts.sha256" "$prior/inputs.sha256" "$build/artifacts.sha256" "$ic/inputs.sha256" "$ic/artifacts.sha256" > parents.sha256
cp "$build/ramses_final3d" .
cmp "$build/ramses_final3d" ramses_final3d
tools=provenance/tools
ref=provenance/results
git -C "$repo" archive "$rev" "$tools" "$ref/g480_reader_1758652" "$ref/g480_reader_1758575/target.xyz" | tar -xf -
for i in 8 9 10 11; do ln -s "$ic/ics/level_$(printf '%03d' "$i")" "ic$i"; done
mkdir resume
printf 'Group 480 L11 z49 DMO restart test. nstepmax=2 noutput=2 aout=0.0204,1.1 tout=2*1e100 foutput=fbackup=1000000000. One HDF5 checkpoint estimated 6 GiB, no backup. Resume noutput=1 aout=1.1 tout=1e100 with identical periodic clocks, no dumps. free_bytes=%s\n%s/effective.nml\n%s/resume/effective.nml\n' "$free" "$root" "$root" > storage.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_checkpoint.py" stage "$prior" "$ic"
cat storage.txt effective.nml
if [[ "$G480_TOLERANCE" == tight ]]; then
    for name in effective.nml resume/effective.nml; do
        cmp "$name" <(git -C "$repo" show "$rev:$ref/g480_checkpoint_1760906/$name" | sed 's/^  epsilon=1.0d-4$/  epsilon=1.0d-6/')
        grep -Fxq '  epsilon=1.0d-6' "$name"
    done
fi
sha256sum resume/effective.nml target.xyz ramses_final3d effective.nml revision.txt job.sbatch parents.sha256 storage.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
if compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_checkpoint.py" inspect "$prior"
sha256sum output_00001/data_00001.h5 > snapshot.sha256
sha256sum -c --status inputs.sha256 parents.sha256
(
    cd resume
    mkdir output_00001
    ln -s ../../output_00001/data_00001.h5 output_00001/data_00001.h5
    srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
    test "$(echo output_*)" = output_00001
    if compgen -G 'backup_*' || compgen -G '*.h5'; then exit 1; fi
)
sha256sum -c --status inputs.sha256 parents.sha256 snapshot.sha256
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_checkpoint.py" replay
sha256sum inputs.sha256 run.log resume/run.log snapshot.sha256 checkpoint.json replay.json > artifacts.sha256
echo G480_CHECKPOINT_REPLAY > COMPLETE
