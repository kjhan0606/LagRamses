#!/bin/bash
#SBATCH --job-name=rar-dr2h-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_overlap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_overlap.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_overlap_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_wallaby_frame,rar_paper2_dr2h_overlap,rar_paper2_wallaby_optical_geometry}.py provenance/results/{wallaby_dr2_mom0_inputs/files.csv,rar_wallaby_dr2_screen_1765059/screen.csv,wallaby_dr2h_paper2_frame/frame.csv,rar_p2_dr2h_optical_1769304/footprint.csv,rar_p2_dr2h_chancount_1773200/manifest.csv} \
    provenance/results/{wallaby_dr1_paper2_frame,rar_feature_sample_20261203/centres.csv,mhongoose_centres/geometry.csv,lvhis_inputs/positions.csv,halogas_1762090/screen.csv,wallaby_dr2_morphology_inputs/morphology.csv,things_meta_1764128/screen.csv,vla_angst_metadata/screen.csv,mhongoose_dr3_screen_inputs/targets.csv,rar_awes_screen_1765671/screen.csv} | tar xf -
(cd provenance/results/wallaby_dr1_paper2_frame && sha256sum --strict --status -c inputs.sha256)
s4g=/home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv
printf '%s  %s\n' 335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357 "$s4g" | sha256sum --status -c -
sha256sum "$s4g" provenance/tools/*.py provenance/results/*/*.csv revision.txt job.sbatch > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_paper2_dr2h_overlap.py "$s4g" /gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_chancount_1773200/channel_count > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.txt overlap.csv > artifacts.sha256
printf '%s\n' WALLABY_DR2H_PAPER2_OVERLAP_COMPLETE > COMPLETE
