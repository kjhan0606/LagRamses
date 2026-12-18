#!/bin/bash
#SBATCH --job-name=rar-g434-fields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_path_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_path_compare_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_path_compare.sbatch")
extra=()
case "$2" in
early)
    q=$base/runs/qumond_g434_sources_1765622
    f=$base/runs/lcdm_g434_fullphysics_epoch_1767665
    p=$base/analysis/g434_fullphysics_pair_1767729
    num=00004;;
late)
    q=$base/runs/qumond_g434_sources_1765639
    f=$base/runs/lcdm_g434_fullphysics_fresh_1767882
    p=$base/analysis/g434_fullphysics_pair_1767891
    r=$base/runs/lcdm_g434_fullphysics_restart_1767881
    p2=$base/analysis/g434_fullphysics_pair_1767901
    num=00005
    extra=("$r/output_00002/data_00002.h5" "$p2/thermal.json");;
*) exit 2;;
esac
out=$base/analysis/g434_path_compare_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$2 existing snapshots only, no new snapshots or backups" > output_policy.txt
for d in "$q" "$f" "$p" ${r:+"$r"} ${p2:+"$p2"}; do
    (cd "$d";test -s COMPLETE;sha256sum -c --strict --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> inputs.sha256
done
(cd "$q";sha256sum -c --strict --status checkpoint.sha256)
m1=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap
m2=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
for m in "$m1" "$m2";do grep -F "  $m" "$p/inputs.sha256" >> inputs.sha256; done
git -C "$repo" archive "$rev" -- provenance/tools/{g434_path_compare,g434_matched_velocity,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py "$q/checkpoint.sha256" "$q/output_$num/info_$num.txt" >> inputs.sha256
sha256sum -c --strict --status inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_path_compare.py \
 "$m1" "$m2" "$q/output_$num/data_$num.h5" "$f/output_00001/data_00001.h5" "$p/thermal.json" "${extra[@]}" > fields.json
sha256sum -c --strict --status inputs.sha256
sha256sum inputs.sha256 revision.txt output_policy.txt job.sbatch fields.json > artifacts.sha256
echo G434_FIELDS_VERIFIED > COMPLETE
