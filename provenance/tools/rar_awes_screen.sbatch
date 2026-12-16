#!/bin/bash
#SBATCH --job-name=rar-awes-screen
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_awes_screen_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_awes_screen_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pinned revision}
runner=provenance/tools/rar_awes_screen.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
s4g=/home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv
root=/gpfs/kjhan/RAR_QUMOND/analysis/rar_awes_screen_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
inputs=(provenance/results/{rar_awes_morphology_inputs/catalog.tsv,rar_feature_sample_20261203/centres.csv}
        provenance/results/{mhongoose_centres/geometry,lvhis_inputs/positions,halogas_1762090/screen}.csv
        provenance/results/rar_wallaby_dr2_screen_1765059/screen.csv
        provenance/tools/{rar_awes_screen,rar_wallaby_dr2_screen}.py)
git -C "$repo" archive "$rev" "${inputs[@]}" | tar xf -
printf '%s  %s\n' 335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357 "$s4g" > inputs.sha256
sha256sum job.sbatch revision.txt "${inputs[@]}" >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_awes_screen.py \
    provenance/results/rar_awes_morphology_inputs/catalog.tsv "$s4g" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json screen.csv > artifacts.sha256
printf '%s\n' RAR_AWES_METADATA_SCREEN_COMPLETE > COMPLETE
