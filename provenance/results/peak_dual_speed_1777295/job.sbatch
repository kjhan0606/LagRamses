#!/bin/bash
#SBATCH --job-name=rar-q14-speed
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_speed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_speed_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_dual_speed_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_dual_speed.sbatch")
echo "$1" > revision.txt
cp "$0" job.sbatch
ln -s "$base/runs/peak_dual_series_1776625" ref
ln -s "$base/runs/peak_dual_predict_1777291" trial
grep -Fxq DUAL_SERIES_VERIFIED ref/COMPLETE
grep -Fxq DUAL_PREDICT_FINISHED trial/COMPLETE
for d in ref trial;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
done
cmp ref/ramses_final3d trial/ramses_final3d
cp ref/check_{qumond_cosmo_step,grafic_zoom_reader}.py .
for name in peak_dual_speed lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py {ref,trial}/{inputs,artifacts,full}.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_dual_speed.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo DUAL_SPEED_VERIFIED > COMPLETE
