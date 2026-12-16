#!/bin/bash
#SBATCH --job-name=rar-wallaby-dr2-screen
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_wallaby_dr2_screen_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_wallaby_dr2_screen_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_wallaby_dr2_screen.sbatch")
out=$base/analysis/rar_wallaby_dr2_screen_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/rar_wallaby_dr2_screen.py \
    provenance/results/{wallaby_dr2_morphology_inputs,rar_feature_sample_20261203/centres.csv,mhongoose_centres/geometry.csv,lvhis_inputs/positions.csv,halogas_1762090/screen.csv} | tar xf -
(cd provenance/results/wallaby_dr2_morphology_inputs; sha256sum --strict --status -c inputs.sha256)
s4g=/home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv
printf '%s  %s\n' 335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357 "$s4g" | sha256sum --status -c -
sha256sum "$s4g" provenance/tools/rar_wallaby_dr2_screen.py \
    provenance/results/*/*.csv revision.txt job.sbatch > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/rar_wallaby_dr2_screen.py "$s4g" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.txt screen.csv > artifacts.sha256
printf '%s\n' WALLABY_DR2_MORPHOLOGY_SCREEN_COMPLETE > COMPLETE
