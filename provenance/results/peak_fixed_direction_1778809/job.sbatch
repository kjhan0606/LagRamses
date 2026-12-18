#!/bin/bash
#SBATCH --job-name=rar-fixed-dir
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_direction_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_direction_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_fixed_direction_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_fixed_direction.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_fixed_direction.py" > compare.py
sha256sum compare.py > inputs.sha256
case $2 in
    early)
        ln -s "$base/analysis/peak_fixed_pc_1778776" early
        cmp early/artifacts.sha256 <(git -C "$repo" show "$1:provenance/results/peak_fixed_pc_1778776/artifacts.sha256")
        ln -s "$base/analysis/peak_fixed_ratio_1778806" ratio
        cmp ratio/artifacts.sha256 <(git -C "$repo" show "$1:provenance/results/peak_fixed_ratio_1778806/artifacts.sha256")
        dirs=(early) ;;
    segment)
        ln -s "$base/analysis/peak_fixed_pc_1778797" q
        ln -s "$base/analysis/peak_fixed_pc_1778801" n
        ln -s "$base/analysis/peak_fixed_ratio_1778808" ratio
        dirs=(q n) ;;
    *) exit 2 ;;
esac
(cd ratio;grep -Fxq "FIXED_RATIO_VERIFIED $2" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
sha256sum ratio/{artifacts.sha256,summary.json} >> inputs.sha256
for d in "${dirs[@]}";do
    grep -F "  $d/vectors.npz" ratio/inputs.sha256 | sha256sum --strict --status -c -
    (cd "$d";grep -Fxq FIXED_PC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,vectors.npz,summary.json} >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB compare.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo "FIXED_DIRECTION_VERIFIED $2" > COMPLETE
