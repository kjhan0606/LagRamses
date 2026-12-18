#!/bin/bash
#SBATCH --job-name=rar-pair100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_pair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
mode=${2:?mode}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_pair.sbatch")
out=$base/analysis/peak_parent_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode, existing inputs only, no snapshots or backups" > output_policy.txt
verify() (cd "$1"; grep -Fxq "$2" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
sel=$base/analysis/peak_random_parent_1772856
verify "$sel" RANDOM_PARENT_MEASURED
cp "$sel/summary.json" selection.json
if [[ $mode == initial ]]; then
    ln -s "$base/initial_conditions/peak_parent_music_1772889" music
    verify music PAIRED_PARENT_FIELDS_VERIFIED
    sha256sum music/{q,l}/ics/level_008/ic_{deltab,velb?} > inputs.sha256
else
    test "$mode" = pair
    prior=$base/analysis/peak_parent_pair_${3:?initial job}
    verify "$prior" initial_VERIFIED
    cmp "$prior/selection.json" selection.json
    test "$3" = 1773009
    cmp "$prior/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_parent_pair_1773009/artifacts.sha256")
    git -C "$repo" diff --exit-code "$(cat "$prior/revision.txt")" "$rev" -- provenance/tools/peak_parent_pair.py
    cp "$prior/summary.json" baseline.json
    q=$base/runs/peak_parent_qepoch_1773594
    l=$base/runs/peak_parent_lepoch_1773600
    if [[ $# -gt 3 ]]; then
        [[ $# == 4 && $4 =~ ^[0-9]+$ ]]
        q=$base/runs/peak_parent_qepoch_minmod_1774530
        l=$base/runs/peak_parent_lepoch_$4
        for path in "$q" "$l";do grep -Fxq ' slope_type=1' "$path/effective.nml";done
        grep -Fq "  $q/summary.json" "$l/inputs.sha256"
    fi
    verify "$q" Q100_EPOCH_VERIFIED
    verify "$l" LCDM100_EPOCH_VERIFIED
    for k in q l; do
        cmp "${!k}/selection.json" selection.json
        cp "${!k}/summary.json" "$k.json"
    done
    sha256sum baseline.json q.json l.json > inputs.sha256
fi
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_pair,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt selection.json output_policy.txt provenance/tools/*.py tests/*.py >> inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python3 -sB provenance/tools/peak_parent_pair.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json revision.txt job.sbatch output_policy.txt > artifacts.sha256
echo "${mode}_VERIFIED" > COMPLETE
