#!/bin/bash
#SBATCH --job-name=rar-frame
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_frame_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_frame_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_frame.sbatch")
out=$base/ic1954_frame_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$2" > mode.txt
git -C "$repo" show "$rev:provenance/tools/ic1954_frame.py" > frame.py
git -C "$repo" show "54a199c0:provenance/results/ic1954_spatial_1765752_1765764/force/predictions/signed_forces.csv" > prior.csv
case "$2" in
    prior) ;;
    full)
        case ${IC1954_SOURCE_JOB:-1776734} in
            1776734) parent_rev=9cd71dc0 ;;
            1777113) parent_rev=ac89219d ;;
            *) exit 2 ;;
        esac
        source=$base/ic1954_blind_${IC1954_SOURCE_JOB:-1776734}
        cmp "$source/revision.txt" <(git -C "$repo" rev-parse "$parent_rev")
        echo "$source" > source.txt
        (cd "$source";grep -Fxq angular mode.txt;grep -Fxq IC1954_BLIND_PREDICTIONS_COMPLETE COMPLETE;sha256sum --strict --status -c artifacts.sha256)
        cp "$source/predictions/signed_forces.csv" fine.csv
        cp "$source/predictions/radial_samples.csv" rays.csv ;;
    *) exit 2 ;;
esac
sha256sum *.py *.csv > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB frame.py "$2" > summary.json
test -f source.txt || echo archived > source.txt
sha256sum source.txt job.sbatch revision.txt inputs.sha256 mode.txt summary.json > artifacts.sha256
echo FRAME_MATCH_VERIFIED > COMPLETE
