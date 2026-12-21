#!/bin/bash
#SBATCH --job-name=rar-target-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/target_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/target_overlap_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/target_overlap.sbatch)
out=$base/analysis/target_overlap_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
show tools/target_overlap.py >measure.py
for anchor in NGC2403 DDO47 NGC1744 NGC7793; do
    case "$anchor" in
        NGC2403) src=lcdm_photometric_zoom_1578501; ids="434 451";;
        DDO47) src=ddo47_trace_1756700/products; ids="973 1059";;
        NGC1744) src=ngc1744_parent_1758264/products; ids="450 470";;
        NGC7793) src=ngc7793_parent_trace_1768651; ids="503 487";;
    esac
    mkdir "$anchor"
    for file in summary.json center_sensitivity.json shortlist.csv; do show "results/$src/$file" >"$anchor/$file"; done
    if [[ $anchor == NGC7793 ]]; then
        dir=$base/analysis/lcdm_ngc7793_shared_anchor_trace_1768651
        (cd "$dir"; cmp results.sha256 <(show "results/$src/results.sha256"); sha256sum --strict --status -c results.sha256)
        for file in candidate_traces.npz points_g503.txt points_g487.txt; do ln -s "$dir/$file" "$anchor/$file"; done
    else
        show "results/$src/candidate_traces.npz" >"$anchor/candidate_traces.npz"
        for id in $ids; do show "results/$src/points_g$id.txt" >"$anchor/points_g$id.txt"; done
    fi
done
sha256sum NGC*/* DDO47/* >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB measure.py >summary.json
sha256sum revision.txt inputs.sha256 measure.py summary.json overlap.csv targets.csv >artifacts.sha256
echo PARENT_TARGET_OVERLAP_MEASURED >COMPLETE
