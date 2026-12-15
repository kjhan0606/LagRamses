#!/bin/bash
#SBATCH --job-name=rar-g480_econs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_econs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_econs_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_econs.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/g480_econs_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
module purge
pair=$base/../runs/g480_id_pair_1761061
src=$base/../runs/g480_tight_1760953
grep -Fxq G480_PARTICLE_COMPARISON_ONLY "$pair/COMPLETE"
cmp "$src/snapshot.sha256" <(git -C "$repo" show "$rev:provenance/results/g480_tight_1760953/launch/snapshot.sha256")
(cd "$src"; sha256sum -c --status snapshot.sha256)
(cd "$pair"; grep -E "  (resume/)?run.log$" artifacts.sha256 |sha256sum -c --status)
cp "$pair/run.log" continuous.log
cp "$pair/resume/run.log" resumed.log
git -C "$repo" show "$rev:provenance/tools/g480_econs.py" > energy.py
sha256sum "$src/snapshot.sha256" "$pair/artifacts.sha256" > parents.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IB energy.py "$src/output_00001/data_00001.h5"
sha256sum -c --status parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 energy.py continuous.log resumed.log energy.json > artifacts.sha256
echo G480_SHARED_REFERENCE > COMPLETE
