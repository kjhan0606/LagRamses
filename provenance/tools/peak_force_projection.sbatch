#!/bin/bash
#SBATCH --job-name=rar-force-proj
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_projection_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_force_projection_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_force_projection.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_force_projection.py" > compare.py
sha256sum compare.py > inputs.sha256
case $2 in
    early)
        ln -s "$base/analysis/peak_fixed_pc_1778776" early
        cmp early/artifacts.sha256 <(git -C "$repo" show "$1:provenance/results/peak_fixed_pc_1778776/artifacts.sha256")
        dirs=(early) ;;
    segment)
        ln -s "$base/analysis/peak_fixed_pc_1778797" q
        ln -s "$base/analysis/peak_fixed_pc_1778801" n
        ln -s "$base/analysis/peak_fixed_pc_1779099" l
        dirs=(q n l) ;;
    *) exit 2 ;;
esac
for d in "${dirs[@]}";do
    (cd "$d";grep -Fxq FIXED_PC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,vectors.npz,summary.json} >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB compare.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo "FORCE_PROJECTION_VERIFIED $2" > COMPLETE
