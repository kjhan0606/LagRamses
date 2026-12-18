#!/bin/bash
#SBATCH --job-name=rar-angular-score
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_angular_score_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_angular_score_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_angular_score.sbatch")
root=$base/analysis/ic1954_angular_score_$SLURM_JOB_ID
mkdir "$root";cd "$root"
echo "$rev" > revision.txt
echo "$2" > mode.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/ic1954_angular_score.py" > score.py
for arg in ic1954_even_force_1776722/{weights.json,margins.tsv} ic1954_blind_1775038/predictions/radial_samples.csv ic1954_spatial_1765752_1765764/force/predictions/signed_forces.csv; do
    test "$(git -C "$repo" rev-parse "$rev:provenance/results/$arg")" = "$(git -C "$repo" rev-parse "54a199c0:provenance/results/$arg")"
    git -C "$repo" show "$rev:provenance/results/$arg" > "${arg##*/}"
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
        case ${IC1954_SOURCE_JOB:-1776734} in
            1776734) parent_rev=9cd71dc0 ;;
            1777113) parent_rev=ac89219d ;;
            *) exit 2 ;;
        esac
        source=$base/analysis/ic1954_blind_${IC1954_SOURCE_JOB:-1776734}
        cmp "$source/revision.txt" <(git -C "$repo" rev-parse "$parent_rev")
        echo "$source" > source.txt
        (cd "$source";grep -Fxq angular mode.txt;grep -Fxq IC1954_BLIND_PREDICTIONS_COMPLETE COMPLETE;sha256sum --strict --status -c artifacts.sha256)
        cp "$source/predictions/radial_samples.csv" fine.csv ;;
    prior) ;;
    *) exit 2 ;;
esac
sha256sum score.py *.json *.csv margins.tsv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB score.py "$2"
test -f source.txt || echo archived > source.txt
sha256sum source.txt job.sbatch bank.txt revision.txt mode.txt inputs.sha256 score.py scores.tsv > artifacts.sha256
echo ANGULAR_TRANSFER_VERIFIED > COMPLETE
