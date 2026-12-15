#!/bin/bash
#SBATCH --job-name=rar-g480-members
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_members_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_members_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_members.sbatch")
low=$base/initial_conditions/dmo_g480_l11_1758457
high=$base/initial_conditions/dmo_g480_l12_1758504
grep -Fxq 48276dacd9802f940cf23820d8374e88439b2c6f "$low/revision.txt"
grep -Fxq bd4c88be2ad0f79a12f4dd71e6a82a08fc1d4822 "$high/revision.txt"
root=$base/analysis/g480_members_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
parent=provenance/results/ngc1744_parent_1758264
regions=provenance/results/ngc1744_regions_1758353
git -C "$repo" archive "$rev" provenance/tools "$parent" "$regions" | tar -xf -
(cd "$parent"; sha256sum -c --status artifacts.sha256)
(cd "$regions"; sha256sum -c --status artifacts.sha256)
sed -n '1p;4p;7p' "$parent/parents.sha256" > parents.sha256
sha256sum -c --status parents.sha256
for dir in "$low" "$high"; do
    (cd "$dir"; sha256sum -c --status inputs.sha256)
    sha256sum "$dir"/{forecast.json,points.txt,work/wnoise_00{08,09,10,11}.bin} >> parents.sha256
done
grep -A9 'Grid structure for density convolution:' "$low/work/music.conf_log.txt" > low.log
grep -A9 'Grid structure for density convolution:' "$high/work/music.conf_log.txt" > high.log
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_members.py "$base"
sha256sum -c --status parents.sha256
grep -A9 'Grid structure for density convolution:' "$low/work/music.conf_log.txt" | cmp - low.log
grep -A9 'Grid structure for density convolution:' "$high/work/music.conf_log.txt" | cmp - high.log
sha256sum revision.txt job.sbatch parents.sha256 high.log low.log shared.csv labels.npz > artifacts.sha256
echo G480_MEMBERS_ONLY > COMPLETE
