#!/bin/bash
#SBATCH --job-name=rar-g480-pre
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_reach_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_reach_test_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_reach_test.sbatch")
members=$base/analysis/g480_members_1758840
root=$base/analysis/g480_reach_test_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
git -C "$repo" archive "$rev" provenance/tools provenance/results/g480_buffer_1761414/buffer.csv provenance/results/g480_members_1758840 | tar -xf -
cmp "$members/artifacts.sha256" provenance/results/g480_members_1758840/artifacts.sha256
grep -Fxq G480_MEMBERS_ONLY "$members/COMPLETE"
(cd "$members"; sha256sum -c --status artifacts.sha256)
sha256sum "$members/labels.npz" > parents.sha256
pair=$base/runs/g480_position_1761742
sites=$base/runs/g480_sites_1761087
grep -Fxq G480_POSITION_REPLAY "$pair/COMPLETE"
grep -Fxq G480_SITE_COMPARISON_ONLY "$sites/COMPLETE"
cmp "$members/labels.npz" "$sites/labels.npz"
for d in "$pair" "$sites"; do
    (cd "$d"; sha256sum -c --status inputs.sha256 artifacts.sha256)
    sha256sum "$d/inputs.sha256" "$d/artifacts.sha256" >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_reach.py test "$pair" "$sites"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 buffer.csv > artifacts.sha256
echo G480_REACH_TEST > COMPLETE
