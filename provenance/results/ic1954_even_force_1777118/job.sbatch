#!/bin/bash
#SBATCH --job-name=rar-ic1954-even
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_even_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_even_force_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_even_force.sbatch")
root=$base/analysis/ic1954_even_force_$SLURM_JOB_ID
mkdir "$root";cd "$root"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/ic1954_even_force.py" > measure.py
d=provenance/results/ic1954_blind_1775038
git -C "$repo" show "$rev:$d/artifacts.sha256" | grep -E '  predictions/(radial_samples.csv|report.json)$' | sed 's|  predictions/|  |' > sources.sha256
test "$(wc -l < sources.sha256)" = 2
for f in radial_samples.csv report.json;do git -C "$repo" show "$rev:$d/predictions/$f" > "$f";done
sha256sum --strict --status -c sources.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
case ${2:-base} in
    base) options=() ;;
    fine)
        case ${IC1954_SOURCE_JOB:-1776734} in
            1776734) parent_rev=9cd71dc0 ;;
            1777113) parent_rev=ac89219d ;;
            *) exit 2 ;;
        esac
        source=$base/analysis/ic1954_blind_${IC1954_SOURCE_JOB:-1776734}
        cmp "$source/revision.txt" <(git -C "$repo" rev-parse "$parent_rev")
        echo "$source" > source.txt
        (cd "$source";grep -Fxq angular mode.txt;grep -Fxq IC1954_BLIND_PREDICTIONS_COMPLETE COMPLETE;sha256sum --strict --status -c artifacts.sha256)
        cp "$source/predictions/radial_samples.csv" fine.csv
        sha256sum fine.csv >> sources.sha256
        options=(fine) ;;
    joint|stream) options=("$2") ;;
    *) exit 2 ;;
esac
echo "${2:-base}" > mode.txt
/home/kjhan/miniconda3/bin/python -IsB measure.py "${options[@]}" > weights.json
test -f source.txt || echo archived > source.txt
sha256sum source.txt job.sbatch revision.txt mode.txt sources.sha256 measure.py margins.tsv weights.json > artifacts.sha256
echo EVEN_FORCE_SEPARATION_VERIFIED > COMPLETE
