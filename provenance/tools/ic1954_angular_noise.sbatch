#!/bin/bash
#SBATCH --job-name=rar-angular-noise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_angular_noise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_angular_noise_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_angular_noise.sbatch")
root=$base/analysis/ic1954_angular_noise_$SLURM_JOB_ID
mkdir "$root";cd "$root"
echo "$rev" > revision.txt
echo "$2" > mode.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/ic1954_angular_noise.py" > noise.py
for f in ic1954_even_force_1776722/{weights.json,margins.tsv} mhongoose_dr3_photometry_1765694/light.json;do
    git -C "$repo" show "54a199c0:provenance/results/$f" > "${f##*/}"
done
case ${3:-1776722} in
    1776722) ;;
    1776779)
        for f in weights.json margins.tsv; do
            git -C "$repo" show "55ebcd8e:provenance/results/ic1954_even_force_1776779/$f" > "$f"
        done ;;
    *) exit 2 ;;
esac
echo "${3:-1776722}" > bank.txt
case $2 in
    full)
        [[ ${4:-1776739} =~ ^[0-9]+$ ]]
        prior=$base/analysis/ic1954_angular_score_${4:-1776739}
        (cd "$prior";grep -Fxq full mode.txt;grep -Fxq ANGULAR_TRANSFER_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
        cmp weights.json "$prior/weights.json"
        cp "$prior/scores.tsv" . ;;
    train) ;;
    *) exit 2 ;;
esac
sha256sum noise.py *.tsv *.json > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB noise.py "$2" > summary.json
sha256sum job.sbatch bank.txt revision.txt mode.txt inputs.sha256 noise.py sensitivity.tsv summary.json > artifacts.sha256
echo ANGULAR_NOISE_VERIFIED > COMPLETE
