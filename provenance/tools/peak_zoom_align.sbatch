#!/bin/bash
#SBATCH --job-name=rar-zoom-align-l
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_align_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_align_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
site=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_zoom_align.sbatch)
root=$base/analysis/peak_zoom_align_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read existing $site zooms for both epochs. No simulation, snapshots or backups. 1 GiB for tables." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
case "$site" in
    l_PP) id=1793614 input_rev=79856165d75d895a4913544671d8bb8f11fd0373 ;;
    q_PP) id=$3 input_rev=$rev; [[ $id =~ ^[0-9]+$ ]] ;;
    *) exit 2 ;;
esac
prior=$base/analysis/peak_gas_impulse_$id
(cd "$prior"
 grep -Fxq "GAS_IMPULSE_VERIFIED $site qnl" COMPLETE
 cmp job.sbatch <(show tools/peak_gas_impulse.sbatch)
 grep -Fxq "$input_rev" revision.txt
 cmp peak_gas_impulse.py <(git -C "$repo" show "$input_rev:provenance/tools/peak_gas_impulse.py")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $site == l_PP ]];then
    cmp "$prior/artifacts.sha256" <(show results/peak_gas_impulse_1793614/artifacts.sha256)
else
    test "$prior/l1" -ef "$base/runs/peak_qpp_lsegment_1790654"
fi
cp "$prior"/{site.json,summary.json} .
for model in l q n;do
    for epoch in 0 1;do
        name=$model$epoch
        ln -s "$(readlink -f "$prior/$name")" "$name"
        (cd "$name"
         sha256sum --strict --status -c artifacts.sha256
         if test -f full.sha256;then sha256sum --strict --status -c full.sha256
         else grep -q 'output_00001/data_00001.h5$' artifacts.sha256;fi)
        sha256sum "$name"/{artifacts.sha256,COMPLETE} >>inputs.sha256
    done
done
git -C "$repo" archive "$rev" -- provenance/tools/{peak_zoom_align,peak_gas_impulse,peak_align,g434_align,g434_resolve,g434_matched_thermal,qumond_remap_fft,qumond_remap_source,paired_composite,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units,peak_uniform_force,peak_reference_aperture_evolution,g434_matched_density,lcdm_g434_mode_pairs}.py |tar xf -
sha256sum "$prior/artifacts.sha256" "$prior/inputs.sha256" *.json *.txt job.sbatch provenance/tools/*.py >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
env -u PYTHONOPTIMIZE -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_zoom_align.py "$site"
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 zoom.csv >artifacts.sha256
echo "ZOOM_FORCE_ALIGNMENT_$site" >COMPLETE
