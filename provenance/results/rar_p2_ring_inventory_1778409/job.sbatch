#!/bin/bash
#SBATCH --job-name=rar-p2-rings
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_ring_inventory_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_ring_inventory_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_ring_inventory.sbatch")
out=$base/rar_p2_ring_inventory_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/rar_paper2_ring_inventory.py" > inventory.py
git -C "$repo" archive "$1" provenance/results/rar_p2_{wallaby_hi_radial_1769068,wallaby_hi_radial_1769213,dr2h_hi_1773203}/{hi_summary,hi_fits}.csv provenance/results/rar_p2_{wallaby_optgeom_1769032,wallaby_optgeom_additional_20261217,dr2h_profiles_1773173}/stellar_profiles.csv provenance/results/rar_p2_{wallaby_force_1769157,dr2h_predict_1773349}/accelerations.csv | tar xf -
sha256sum provenance/results/*/*.csv > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB inventory.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt inventory.py rings.csv pending.csv > artifacts.sha256
echo RING_INVENTORY_VERIFIED > COMPLETE
