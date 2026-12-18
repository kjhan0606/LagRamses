#!/bin/bash
#SBATCH --job-name=rar-radius
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_radial_change_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_radial_change_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
out=$base/peak_radial_change_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_radial_change.sbatch")
echo "$1" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$1:provenance/tools/peak_radial_change.py" > analyze.py
ln -s "$base/peak_fixed_radial_1777201" fine
ln -s "$base/peak_fixed_radial_1777202" coarse
for d in fine coarse;do
    (cd "$d";grep -Fxq APERTURE_GRAVITY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
done
cmp fine/target.json coarse/target.json
sha256sum {fine,coarse}/{summary.json,fixed.tsv,target.json} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$out/cache" MPLBACKEND=Agg
/home/kjhan/miniconda3/bin/python -IsB analyze.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 analyze.py summary.json change.{tsv,pdf,png} > artifacts.sha256
echo RADIAL_CHANGE_VERIFIED > COMPLETE
