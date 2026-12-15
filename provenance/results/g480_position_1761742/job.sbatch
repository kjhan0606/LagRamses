#!/bin/bash
#SBATCH --job-name=rar-g480-pos
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_position_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_position_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
build=$base/builds/g480_position_1761729
old=$base/runs/g480_tight_1760953
ref=provenance/results/g480_tight_1760953
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_position.sbatch")
test "$SLURM_NTASKS" = 8
grep -Fxq G480_POSITION_BUILD_ONLY "$build/COMPLETE"
grep -Fxq runner=2e0331edfe0fe50feecca856f86acceecd44b9c3 "$build/revisions.txt"
(cd "$build"; sha256sum -c --status artifacts.sha256)
pair=$base/runs/g480_id_pair_1761061
grep -Fxq G480_PARTICLE_COMPARISON_ONLY "$pair/COMPLETE"
(cd "$pair"; sha256sum -c --status inputs.sha256 artifacts.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 17179869184
root=$base/runs/g480_position_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
cp "$build/ramses_final3d" "$pair/target.xyz" .
cmp ramses_final3d "$build/ramses_final3d"
ic=$base/initial_conditions/dmo_g480_l11_1758457
grep -Fxq G480_DMO_IC_VERIFIED "$ic/COMPLETE"
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256)
for i in 8 9 10 11; do ln -s "$ic/ics/level_$(printf '%03d' "$i")" "ic$i"; done
sed 's/^  epsilon=1.0d-4$/  epsilon=1.0d-6/' "$base/runs/g480_deep_1760820/effective.nml" > effective.nml
cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/g480_deep_1760820/effective.nml" |sed 's/^  epsilon=1.0d-4$/  epsilon=1.0d-6/')
grep -Fxq '  epsilon=1.0d-6' effective.nml
cmp effective.nml "$pair/effective.nml"
git -C "$repo" show "$rev:provenance/results/g480_members_1758840/labels.npz" > labels.npz
git -C "$repo" show "$rev:provenance/tools/g480_position.py" > audit.py
echo "Group 480 2-step DMO position replay, noutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000. No snapshots or backups. 1218620520 bytes in 8 position tables. 3 GiB allowance. free_bytes=$free $root/effective.nml" > storage.txt
cat storage.txt effective.nml
sha256sum "$pair/artifacts.sha256" "$build/artifacts.sha256" "$ic/inputs.sha256" > parents.sha256
sha256sum parents.sha256 effective.nml labels.npz job.sbatch revision.txt ramses_final3d storage.txt audit.py target.xyz "$pair/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
grep -Fq 'Run completed' run.log
if grep -iq 'failed to converge' run.log; then touch FAILED; exit 1; fi
sha256sum -c --status inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IB audit.py "$pair"
sha256sum inputs.sha256 run.log report.json G480_POSITION_*.bin > artifacts.sha256
echo G480_POSITION_REPLAY > COMPLETE
