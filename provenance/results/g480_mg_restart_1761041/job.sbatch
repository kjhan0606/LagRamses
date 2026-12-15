#!/bin/bash
#SBATCH --job-name=rar-g480-mgr
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_mg_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_mg_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
build=$base/builds/g480_mg_1761030
old=$base/runs/g480_tight_1760953
ref=provenance/results/g480_tight_1760953
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_mg_restart.sbatch")
test "$SLURM_NTASKS" = 8
grep -Fxq G480_MG_BUILD_ONLY "$build/COMPLETE"
grep -Fxq runner=e3eb423fc9acf48fbb77c929570aeda037ac19aa "$build/revisions.txt"
(cd "$build"; sha256sum -c --status artifacts.sha256)
cmp "$old/snapshot.sha256" <(git -C "$repo" show "$rev:$ref/launch/snapshot.sha256")
(cd "$old"; sha256sum -c --status inputs.sha256 snapshot.sha256 parents.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/g480_mg_restart_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
cp "$build/ramses_final3d" "$old/resume/effective.nml" .
cmp ramses_final3d "$build/ramses_final3d"
cmp effective.nml <(git -C "$repo" show "$rev:$ref/resume/effective.nml")
git -C "$repo" show "$rev:$ref/resume/run.log.gz" | gzip -dc > previous.log
cmp previous.log "$old/resume/run.log"
mkdir output_00001
ln -s "$old/output_00001/data_00001.h5" output_00001/data_00001.h5
cp "$old/snapshot.sha256" .
git -C "$repo" show "$rev:provenance/tools/g480_mg_restart.py" > audit.py
echo "Short Group 480 DMO restart at step 1 to 2. noutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000. Existing HDF5 only. 0 dumps, 0 backups, 1 GiB allowance. free_bytes=$free $root/effective.nml" > storage.txt
cat storage.txt effective.nml
sha256sum effective.nml previous.log job.sbatch revision.txt ramses_final3d storage.txt audit.py snapshot.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
test "$(echo output_*)" = output_00001
test "$(echo output_00001/*)" = output_00001/data_00001.h5
if compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
sha256sum -c --status inputs.sha256 snapshot.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IB audit.py
sha256sum inputs.sha256 run.log report.json > artifacts.sha256
echo G480_MG_DIAGNOSTIC_ONLY > COMPLETE
