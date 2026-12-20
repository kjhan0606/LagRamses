#!/bin/bash
#SBATCH --job-name=rar-p2-map-transfer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_map_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_map_transfer_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_map_transfer.sbatch)
out=$base/rar_p2_map_transfer_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Only integrated emission, channel counts, optical profiles and model accelerations. No measured rotation data, snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_p2_map_transfer.py >transfer.py
show tools/rar_p2_sphere.py >sphere.py
get(){
    local d=results/rar_p2_$1 name=$2 dest=$3 hash
    show "$d/$name.csv" >"$dest.csv"
    hash=$(show "$d/artifacts.sha256" |awk -v f="$name.csv" '$2==f{print $1}')
    [[ $hash =~ ^[0-9a-f]{64}$ ]]
    echo "$hash  $dest.csv" >>inputs.sha256
}
get ring_inventory_1778409 rings rings
get dr2h_select_1773332 candidates DR2H_targets
get dr2h_sps_1773341 stellar_mass_profiles DR2H_stars
get dr2h_hi_1773203 hi_profiles DR2H_gas
get dr2h_predict_1773349 accelerations DR2H_ref
get wallaby_sps_1769118 stellar_mass_profiles DR1_stars
get wallaby_hi_radial_1769068 hi_profiles DR1_gas
get wallaby_force_1769157 accelerations DR1_ref
get j100426_1778614 source DR1extra_targets
get j100426_1778614 stellar_mass_profiles DR1extra_stars
get j100426_1778614 accelerations DR1extra_ref
get wallaby_hi_radial_1769213 hi_profiles DR1extra_gas
get j125_cv_1794979 summary pilot
show results/rar_p2_dr2h_predict_1773349/inputs.sha256 >frozen.sha256
for f in ngc2403_fr02_periodic_boxes rar_paper2_wallaby_force; do
    git -C "$repo" show "337ce7690464f771ce0c7df971b63785de19bc7e:provenance/tools/$f.py" >"$f.py"
    awk -v f="$f.py" '$2=="provenance/tools/"f {print $1"  "f}' frozen.sha256 >>inputs.sha256
done
test "$(wc -l <inputs.sha256)" = 15
for run in wallaby_hi_radial_1769068 wallaby_hi_radial_1769213 dr2h_hi_1773203;do
    frozen=$base/rar_p2_$run
    cmp "$frozen/inputs.sha256" <(show results/rar_p2_$run/inputs.sha256)
    (cd "$frozen";sha256sum --strict --status -c inputs.sha256)
done
for f in rar_paper2_wallaby_hi_radial rar_paper2_wallaby_optical_geometry;do
    cp "$frozen/provenance/tools/$f.py" .
done
d=$frozen/provenance/results
cp "$d/rar_p2_dr2h_optical_1769304/merged_manifest.csv" DR2H_mom.csv
cp "$d/wallaby_dr2h_paper2_frame/source_metadata.csv" DR2H_meta.csv
cp "$base/rar_p2_dr2h_profiles_1773173/geometry_fits.csv" DR2H_geo.csv
cp "$base/rar_p2_dr2h_chancount_1773200/manifest.csv" DR2H_chan.csv
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" DR2H_counts
frozen=$base/rar_p2_wallaby_hi_radial_1769068
d=$frozen/provenance/results
cp "$d/rar_p2_wallaby_audit_1768732/map_audit.csv" DR1_maps.csv
cp "$d/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv" DR1_geo.csv
cp "$d/wallaby_dr1_paper2_flux/flux.csv" DR1_flux.csv
cp "$d/wallaby_dr1_paper2_source_quality/quality.csv" DR1_quality.csv
cp "$base/rar_p2_wallaby_hi_radial_1769213/provenance/results/rar_p2_wallaby_optgeom_additional_20261217/geometry_fits.csv" DR1extra_geo.csv
cp "$base/rar_p2_wallaby_maps_1768714/manifest.csv" DR1_mom.csv
cp "$base/rar_p2_wallaby_chancount_1768961/manifest.csv" DR1_chan.csv
ln -s "$base/rar_p2_wallaby_maps_1768714/maps" DR1_images
ln -s "$base/rar_p2_wallaby_chancount_1768961/channel_count" DR1_counts
cp "$base/rar_p2_wallaby_force_1769157/provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv" DR1_targets.csv
grep -F '  provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv' <(show results/rar_p2_wallaby_force_1769157/inputs.sha256) |awk '{print $1"  DR1_targets.csv"}' |sha256sum -c --strict --status -
sha256sum job.sbatch revision.txt *.py DR*_geo.csv DR*_mom.csv DR*_chan.csv DR1_{maps,quality,targets,flux}.csv DR2H_meta.csv >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB transfer.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt transfer.py sphere.py inputs.sha256 cross.csv scores.csv fields.csv limits.csv summary.csv progress.txt >artifacts.sha256
echo BLIND_MAP_TRANSFER_VERIFIED >COMPLETE
