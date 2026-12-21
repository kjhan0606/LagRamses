#!/bin/bash
#SBATCH --job-name=rar-n247-hi0
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc247_hi0_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc247_hi0_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc247_hi0_${SLURM_JOB_ID:?}
maps=$root/data/vla_angst/ngc247_four_rings_20261221
revision=${1:?Supply an exact source commit}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc247_ring_coverage.sbatch")
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" show "$revision:provenance/tools/ngc247_ring_coverage.py" > task.py
git -C "$repo" show "$revision:provenance/results/rar_p2_sparcout_1797347/hosts.csv" > hosts.csv
git -C "$repo" show "$revision:provenance/results/rar_fire_law_1797708/best.csv" > best.csv
cat > inputs.sha256 <<EOF
7d694d5ed9831c4d0af044cb1f68f3776aef164cd803938fb958a1961c14a283  $maps/VLA-ANGST_HI_NGC247-nat-Mom0.fits.gz
d4b1c63a7f2688e58d415e5cabcb00122ee5a5ab2eea7d644cbeac891fd1be30  $maps/VLA-ANGST_HI_NGC247-rob-Mom0.fits.gz
c2ecbd745363f2b67fb109034c1cbbb477ad1928e77418f6fd15111c9844d64b  $maps/s4g.csv
EOF
sha256sum -c --status inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB task.py "$maps" . rings.csv
sha256sum task.py job.sbatch revision.txt inputs.sha256 hosts.csv best.csv rings.csv > artifacts.sha256
echo COMPLETE > COMPLETE
