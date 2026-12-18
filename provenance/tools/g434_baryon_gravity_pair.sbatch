#!/bin/bash
#SBATCH --job-name=rar-g434-gravity-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_baryon_gravity_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_baryon_gravity_pair_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
mode=${2:?step72 or z49}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_baryon_gravity_pair.sbatch")
case "$mode" in
    step72) qid=1765622; qnum=00004; nid=1766352; nnum=00002 ;;
    z49) qid=1765640; qnum=00006; nid=1778751; nnum=00004 ;;
    *) exit 2 ;;
esac
q=$base/runs/qumond_g434_sources_$qid
n=$base/runs/qumond_g434_sources_$nid
mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
for item in "$q:G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED" "$n:G434_NEWTON_GRAVITY_CONTROL_VERIFIED"; do
    dir=${item%:*}; marker=${item##*:}
    (cd "$dir"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
done
# The active gravity switch and output/restart clocks are the only allowed
# namelist differences. The two branches share the original baryon ICs.
diff -u <(sed -E '/^[[:space:]]*(nstepmax|foutput|nrestart|informat|aout|use_mond)=/d' "$q/effective.nml") \
        <(sed -E '/^[[:space:]]*(nstepmax|foutput|nrestart|informat|aout|use_mond)=/d' "$n/effective.nml")
out=$base/analysis/g434_baryon_gravity_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf 'Existing snapshots only. No evolution, snapshots or backups; compact JSON and manifests. Mode %s.\n' "$mode" > output_policy.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_baryon_gravity_pair,g434_matched_velocity,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" > inputs.sha256
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py "$q/checkpoint.sha256" "$n/checkpoint.sha256" "$q/effective.nml" "$n/effective.nml" >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_baryon_gravity_pair.py \
    "$q/output_$qnum/data_$qnum.h5" "$n/output_$nnum/data_$nnum.h5" "$mask" fields.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 fields.json output_policy.txt > artifacts.sha256
echo G434_BARYON_GRAVITY_PAIR_VERIFIED > COMPLETE
