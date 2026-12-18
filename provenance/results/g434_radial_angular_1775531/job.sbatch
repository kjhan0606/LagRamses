#!/bin/bash
#SBATCH --job-name=rar-g434-jrad
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_radial_angular_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_radial_angular_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_radial_angular.sbatch")

out=$base/analysis/g434_radial_angular_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap" mask
echo 'f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37  mask' > inputs.sha256
case "$2" in 24) prior=1775506;; 72) prior=1775507;; 195) prior=1775508;; *) exit 2;; esac
parent=$base/analysis/g434_angular_control_$prior
(cd "$parent";grep -Fxq "ANGULAR_CONTROL_VERIFIED $2" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$parent/summary.json" prior.json
sha256sum prior.json >> inputs.sha256
case "$2" in
    24) items=(1764616:00003 1765503:00001 1765335:00003);;
    72) items=(1765622:00004 1766352:00002 epoch_1767665:L); pair=1767729;;
    195) items=(1765639:00005 1774968:00003 fresh_1767882:L); pair=1767891;;
    *) exit 2;;
esac
if [[ $2 != 24 ]];then
    git -C "$repo" show "$rev:provenance/results/g434_fullphysics_pair_$pair/thermal.json" > thermal.json
    git -C "$repo" show "$rev:provenance/results/g434_angular_1775469/angular.json" > angular.json
    sha256sum thermal.json angular.json >> inputs.sha256
fi
args=()
for item in "${items[@]}";do
    num=${item#*:}
    if [[ $num == L ]];then
        dir=$base/runs/lcdm_g434_fullphysics_${item%:*}
        num=00001
        manifest=artifacts.sha256
    else
        dir=$base/runs/qumond_g434_sources_${item%:*}
        manifest=checkpoint.sha256
        if [[ ${#args[@]} == 1 ]];then
            grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED "$dir/COMPLETE"
        else
            grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED "$dir/COMPLETE"
        fi
    fi
    file=output_$num/data_$num.h5
    (cd "$dir";test -s COMPLETE;grep -Fq "  $file" "$manifest";sha256sum --strict --status -c "$manifest")
    sha256sum "$dir/$manifest" "$dir/output_$num/info_$num.txt" >> inputs.sha256
    args+=("$dir/$file")
done
git -C "$repo" archive "$rev" -- provenance/tools/{g434_radial_angular,g434_angular,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_radial_angular.py "$2" "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo "RADIAL_ANGULAR_VERIFIED $2" > COMPLETE
