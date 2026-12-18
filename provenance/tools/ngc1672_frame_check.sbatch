#!/bin/bash
#SBATCH --job-name=rar-1672-frames
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_frame_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_frame_check_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND/analysis
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=$base/ngc1672_frame_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_frame_check.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/ngc1672_frame_check.py" > check.py
for p in hi_geometry:1777388 phangs_geometry:1777389 infrared_geometry:1777390;do
    src=$base/ngc1672_outer_gas_${p#*:}
    g=${p%:*}
    (cd "$src";grep -Fxq NGC1672_FRAMES_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    mkdir "$g";cp "$src"/{job.sbatch,revision.txt,COMPLETE,artifacts.sha256,inputs.sha256,frames.csv,forces_*.csv} "$g/"
    (cd "$g";sha256sum --strict --status -c artifacts.sha256)
    echo "$src" >> sources.txt
done
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB check.py > summary.json
sha256sum job.sbatch revision.txt check.py sources.txt summary.json *_geometry/* > artifacts.sha256
echo NGC1672_FRAMES_CHECKED > COMPLETE
