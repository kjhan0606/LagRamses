#!/bin/bash
#SBATCH --job-name=rar-sites100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_sites_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
mode=${2:?mode}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_sites.sbatch")
out=$base/analysis/peak_parent_sites_$SLURM_JOB_ID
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
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
verify music PAIRED_PARENT_FIELDS_VERIFIED
sha256sum music/{q,l}/ics/level_008/ic_deltab music/l/ics/level_008/ic_posc? > inputs.sha256
extra=sites.npz
if [[ $mode == evolve ]]; then
    prior=$base/analysis/peak_parent_sites_${3:?freeze job}
    verify "$prior" freeze_VERIFIED
    cmp "$prior/selection.json" selection.json
    test "$3" = 1773452
    cmp "$prior/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_parent_sites_1773452/artifacts.sha256")
    git -C "$repo" diff --exit-code "$(cat "$prior/revision.txt")" "$rev" -- provenance/tools/peak_parent_sites.py
    cp "$prior/sites.npz" .
    sha256sum sites.npz >> inputs.sha256
    extra=changes.npz
    items=(q:1773594:Q l:1773600:LCDM n:1773595:N)
    if [[ $# -gt 3 ]];then
        [[ $# == 5 && $4 =~ ^[0-9]+$ && $5 =~ ^[0-9]+$ ]]
        items=(q:minmod_1774530:Q l:$4:LCDM n:minmod_$5:N)
    fi
    for item in "${items[@]}"; do
        IFS=: read -r k job model <<< "$item"
        path=$base/runs/peak_parent_${k}epoch_$job
        if [[ $# == 5 ]];then grep -Fxq ' slope_type=1' "$path/effective.nml";fi
        verify "$path" "${model}100_EPOCH_VERIFIED"
        cmp "$path/selection.json" selection.json
        cp "$path/summary.json" "$k.json"
        ln -s "$path/output_00001/data_00001.h5" "$k.h5"
        sha256sum "$k.h5" "$k.json" >> inputs.sha256
    done
else
    test "$mode" = freeze
fi
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_sites,peak_parent_pair,peak_l13_matter,lcdm_g434_trace_density,lcdm_g434_music_replay,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt selection.json output_policy.txt provenance/tools/*.py tests/*.py >> inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python3 -sB provenance/tools/peak_parent_sites.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum "$extra" inputs.sha256 summary.json revision.txt job.sbatch output_policy.txt > artifacts.sha256
echo "${mode}_VERIFIED" > COMPLETE
