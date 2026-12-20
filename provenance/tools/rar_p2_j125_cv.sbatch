#!/bin/bash
#SBATCH --job-name=rar-p2-j125-cv
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j125_cv_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j125_cv_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_j125_cv.sbatch)
out=$base/rar_p2_j125_cv_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Integrated H I and channel counts only with stellar photometry. No test velocities, snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_p2_j125_cv.py >j125.py
get(){
    local d=results/rar_p2_$1 name=$2 dest=$3
    show "$d/$name.csv" >"$dest.csv"
    hash=$(show "$d/artifacts.sha256" |awk -v f="$name.csv" '$2==f{print $1}')
    [[ $hash =~ ^[0-9a-f]{64}$ ]]
    echo "$hash  $dest.csv" >>inputs.sha256
}
get dr2h_select_1773332 candidates targets
get dr2h_sps_1773341 stellar_mass_profiles stars
get dr2h_hi_1773203 hi_profiles gas
get dr2h_hi_1773203 hi_fits fits
get dr2h_predict_1773349 accelerations reference
show tools/rar_p2_sphere.py >sphere.py
show results/rar_p2_dr2h_predict_1773349/inputs.sha256 >frozen.sha256
for f in ngc2403_fr02_periodic_boxes rar_paper2_wallaby_force; do
    git -C "$repo" show "337ce7690464f771ce0c7df971b63785de19bc7e:provenance/tools/$f.py" >"$f.py"
    awk -v f="$f.py" '$2=="provenance/tools/"f {print $1"  "f}' frozen.sha256 >>inputs.sha256
done
test "$(wc -l <inputs.sha256)" = 7
sha256sum --strict --status -c inputs.sha256
get j125_1794969 predicted baseline
get j125_cv_1794973 summary prior_run
frozen=$base/rar_p2_dr2h_hi_1773203
cmp "$frozen/inputs.sha256" <(show results/rar_p2_dr2h_hi_1773203/inputs.sha256)
(cd "$frozen";sha256sum --strict --status -c inputs.sha256)
for f in rar_paper2_wallaby_hi_radial rar_paper2_wallaby_optical_geometry;do
    cp "$frozen/provenance/tools/$f.py" .
done
d=$frozen/provenance/results
cp "$d/rar_p2_dr2h_optical_1769304/merged_manifest.csv" mom.csv
cp "$d/wallaby_dr2h_paper2_frame/source_metadata.csv" meta.csv
cp "$base/rar_p2_dr2h_profiles_1773173/geometry_fits.csv" geometry.csv
cp "$base/rar_p2_dr2h_chancount_1773200/manifest.csv" chan.csv
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" .
sha256sum mom.csv meta.csv geometry.csv chan.csv rar_paper2_wallaby_{hi_radial,optical_geometry}.py >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB j125.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt j125.py sphere.py inputs.sha256 cross.csv pairs.csv fields.csv summary.csv progress.txt >artifacts.sha256
echo J125956_IMAGE_CROSS_VALIDATION > COMPLETE
