#!/bin/bash
#SBATCH --job-name=rar-g451-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_update_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_update_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
stage=${2:?extend for replay, step621 or z39}
[[ "$rev" =~ ^[a-f0-9]{40}$ ]]
case "$stage" in
    extend) marker=EXTENDED; l=1804770; q=1804769; num=00003 ;;
    step621) marker=STEP621; l=1804836; q=1804835; num=00004 ;;
    z39) marker=Z39; l=1804895; q=1804893; num=00005 ;;
    *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_pair_update.sbatch)
out=$base/analysis/g451_pair_update_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_pair_update g451_region_history g451_centre_rings g451_gas_report \
    g451_birth_conditions g451_radial_flow g451_pair_eta zoom_checkpoint_outlook \
    rar_zoom_ring_forces rar_zoom_gas_rotation ngc2403_radial_contrast \
    zoom_inner_spin zoom_tag_spin zoom_paired_ages ramses_snapshot_units \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density; do
    show "tools/$f.py" >"$f.py"
done
# Only the compact parent selection is needed at a new epoch.
prior=g451_region_history_1860287
show "results/$prior/artifacts.sha256" >selection.sha256
for f in origins.csv.gz membership.csv history.csv; do
    cp "$base/analysis/$prior/$f" .
    grep -F "  $f" selection.sha256 | sha256sum --strict --status -c -
done
if [[ $stage == extend ]]; then
    for file in "$prior"/region_history g451_centre_rings_1860326/centre_rings \
        g451_radial_flow_1860365/spheres g451_birth_conditions_1860574/conditions; do
        show "results/$file.json" >"${file##*/}.json"
    done
fi
paths=()
for m in l q; do
    dir=$base/runs/g451_${stage}_${m}_${!m}
    grep -Fxq "G451_${marker}_VERIFIED $m" "$dir/COMPLETE"
    path=$dir/output_$num/data_$num.h5
    test -f "$path" && test ! -L "$path" || exit 1
    (cd "$dir"
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
     grep -E '  (effective\.nml|ramses_final3d)$' inputs.sha256 | sha256sum --strict --status -c -
     grep -F '  rank_0.log' logs.sha256 | sha256sum --strict --status -c -)
    sha256sum "$dir"/{COMPLETE,summary.json,artifacts.sha256,checkpoint.sha256,logs.sha256,rank_0.log} \
        "$dir"/{inputs.sha256,ramses_final3d,effective.nml} "$dir/output_$num/info_$num.txt" >>sources.sha256
    paths+=("$path")
done
printf '%s %s %s\n' "$stage" "${paths[@]}" >snapshots.txt
shopt -s nullglob
sha256sum *.py *.json *.csv *.csv.gz job.sbatch revision.txt snapshots.txt \
    sources.sha256 selection.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_pair_update.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt snapshots.txt inputs.sha256 sources.sha256 \
    report.json measurements.json >artifacts.sha256
echo "G451_PAIR_VERIFIED $stage" >COMPLETE
