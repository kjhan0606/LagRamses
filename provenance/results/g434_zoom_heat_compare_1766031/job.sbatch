#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=c587075f936cf04bbf07588272f67732e3b4059f
out=$base/analysis/g434_zoom_heat_compare_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
trap 'touch FAILED' ERR
git -C "$repo" show "$revision:provenance/tools/g434_zoom_cooling_compare.py" > compare.py
dirs=()
for arm in 0 1 2 3; do
    path=$(sed -nE 's@^Effective namelist: (/gpfs/kjhan/RAR_QUMOND/analysis/g434_zoom_heat_[0-9]+)/effective.nml$@\1@p' \
        "$base/logs/g434_zoom_heat_1766025_$arm.out")
    test -d "$path"
    (cd "$path"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    dirs+=("$path")
    sha256sum "$path/artifacts.sha256" >> sources.sha256
done
/home/kjhan/miniconda3/bin/python -sB compare.py "${dirs[@]}" > comparison.json
sha256sum job.sbatch compare.py comparison.json sources.sha256 revision.txt > artifacts.sha256
sha256sum --strict --status -c artifacts.sha256 sources.sha256
printf 'G434_ZOOM_COOLING_COMPARISON_VERIFIED\n' > COMPLETE
