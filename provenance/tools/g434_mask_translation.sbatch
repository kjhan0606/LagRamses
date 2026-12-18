#!/bin/bash
#SBATCH --job-name=rar-g434-offsets
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_mask_translation_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_mask_translation_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_mask_translation.sbatch")

m1=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap
m2=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
p=$base/analysis/g434_initial_velocity_1764918
prior=$base/analysis/g434_path_compare_1774311
(cd "$prior";grep -Fxq G434_FIELDS_VERIFIED COMPLETE;sha256sum -c --strict --status artifacts.sha256)
out=$base/analysis/g434_mask_translation_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "GRAFIC only, no new snapshots or backups" > output_policy.txt

    (cd "$p"; grep -Fxq G434_INITIAL_GRAFIC_VELOCITY_VERIFIED COMPLETE; sha256sum -c --strict --status artifacts.sha256)
    grep -F '  /gpfs/' "$p/inputs.sha256" > inputs.sha256
    test "$(wc -l < inputs.sha256)" = 10
    sha256sum "$p/velocity.json" "$p/artifacts.sha256" >> inputs.sha256
sha256sum "$prior/fields.json" >> inputs.sha256
git -C "$repo" archive "$rev" -- provenance/tools/{g434_mask_translation,g434_matched_velocity,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py >> inputs.sha256
sha256sum -c --strict --status inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_mask_translation.py \
 "${m2%/*}" "${m1%/*}" "$prior/fields.json" > fields.json
sha256sum -c --strict --status inputs.sha256
sha256sum inputs.sha256 revision.txt output_policy.txt job.sbatch fields.json translations.tsv > artifacts.sha256
echo G434_OFFSETS_VERIFIED > COMPLETE
