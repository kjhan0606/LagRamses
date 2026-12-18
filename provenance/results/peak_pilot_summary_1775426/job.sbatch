#!/bin/bash
#SBATCH --job-name=rar-pilot-table
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_summary_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
shift
test "$#" -eq 6
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_summary.sbatch")
out=$base/analysis/peak_pilot_summary_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_pilot_summary.py" > analysis.py
git -C "$repo" show "$rev:provenance/results/peak_zoom_sites_1774962/pilot.tsv" > pilot.tsv
for pair in "$@";do
    [[ $pair =~ ^[0-9]+:[0-9]+$ ]]
    z=${pair%:*}
    f=${pair#*:}
    zoom=$base/initial_conditions/peak_pilot_zoom_$z
    flux=$base/analysis/peak_pilot_flux_$f
    test "$(readlink -f "$flux/zoom")" = "$zoom"
    (cd "$zoom";grep -Fxq PAIRED_ZOOM_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    (cd "$flux";grep -Fxq INITIAL_FLUX_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$zoom/pilot.tsv" pilot.tsv
    mkdir z"$z" f"$f"
    cp "$zoom"/{products.sha256,summary.json,inputs.sha256} "z$z/"
    cp "$flux"/{summary.json,inputs.sha256} "f$f/"
    echo "$z $f" >> pairs.txt
done
/home/kjhan/miniconda3/bin/python -B analysis.py > signs.txt
sha256sum job.sbatch revision.txt analysis.py pilot.tsv pairs.txt rates.tsv signs.txt z*/* f*/* > artifacts.sha256
echo PILOTS_MEASURED > COMPLETE
