#!/bin/bash
#SBATCH --job-name=rar-grav100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_gravity_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
mode=${2:?mode}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_gravity.sbatch")
out=$base/analysis/peak_parent_gravity_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode, existing inputs only, no snapshots or backups" > output_policy.txt
verify() (cd "$1"; grep -Fxq "$2" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
q=$base/runs/peak_parent_qepoch_1773594
n=$base/runs/peak_parent_nepoch_1773595
if [[ $# -gt 2 ]];then
    [[ $# == 3 && $3 =~ ^[0-9]+$ && $mode == final ]]
    q=$base/runs/peak_parent_qepoch_minmod_1774530
    n=$base/runs/peak_parent_nepoch_minmod_$3
    grep -Fxq ' slope_type=1' "$q/effective.nml"
fi
cmp "$q/effective.nml" <(sed 's/^ use_mond=.false.$/ use_mond=.true./' "$n/effective.nml")
cmp "$q/selection.json" "$n/selection.json"
cp "$q/selection.json" .
for k in q n; do
    root=${!k}
    if [[ $mode == final ]]; then
        verify "$root" "${k^^}100_EPOCH_VERIFIED"
        cp "$root/summary.json" "$k.json"
        ln -s "$root/output_00001/data_00001.h5" "$k.h5"
        count=0
    else
        test "$mode" = prefix
        (cd "$root"; sha256sum --strict --status -c inputs.sha256)
        count=4
    fi
    cp "$root/rank_0.log" "$k.log"
    cp "$root/inputs.sha256" "$k.inputs"
done
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_gravity,peak_parent_pair,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt *.json *.log *.inputs output_policy.txt provenance/tools/*.py tests/*.py > inputs.sha256
if [[ $mode == final ]]; then sha256sum q.h5 n.h5 >> inputs.sha256; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python3 -sB provenance/tools/peak_parent_gravity.py "$count" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json history.tsv revision.txt job.sbatch output_policy.txt > artifacts.sha256
echo "${mode}_VERIFIED" > COMPLETE
