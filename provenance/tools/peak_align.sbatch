#!/bin/bash
#SBATCH --job-name=rar-peak-align
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_align_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_align_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
seed=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $seed == full || $seed == cut ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_align.sbatch)
root=$base/analysis/peak_align_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "$seed fields, three existing snapshots, no evolution, dumps or backups, 1 GiB for tables." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
if [[ $seed == full ]];then
    ln -s "$base/runs/peak_reference_epoch_1781089" q
    ln -s "$base/runs/peak_reference_epoch_1781202" l
    ln -s "$base/runs/peak_reference_newton_1790987" n
    echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256
f97953423f5bf21ac6f2d207f0d0e589dce6d51c35fc1a92f5c88c6f76b48113  n/artifacts.sha256' >inputs.sha256
    sha256sum --strict --status -c inputs.sha256
    show results/peak_short_law_1794877/sites.csv >reference.csv
else
    prior=$base/analysis/peak_short_law_1794887
    (cd "$prior"
     grep -Fxq PEAK_LAW_MEASURED_paired COMPLETE
     cmp job.sbatch <(show tools/peak_short_law.sbatch)
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cp "$prior/sites.csv" reference.csv
    sha256sum "$prior/artifacts.sha256" >inputs.sha256
    for d in l q n;do
        ln -s "$base/runs/peak_short_1794801_${d}_epoch" "$d"
        grep -Fxq "SHORT_EPOCH_VERIFIED $d" "$d/COMPLETE"
        grep -Fxq "$(sha256sum "$(readlink "$d")/artifacts.sha256")" "$prior/inputs.sha256"
        (cd "$d";sha256sum --strict --status -c products.sha256)
    done
fi
for d in q n l;do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    sha256sum "$d"/{artifacts.sha256,inputs.sha256,summary.json,output_00001/info_00001.txt} >>inputs.sha256
done
cmp n/effective.nml <(sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml)
cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' n/inputs.sha256) <(grep -E '  (ic8/|ssp/|ramses_final3d$)' q/inputs.sha256)
show results/peak_reference_zoom_1781057/pilot.tsv >pilot.tsv
show results/peak_zoom_sites_1774962/catalog.tsv >catalog.tsv
git -C "$repo" archive "$rev" -- provenance/tools/{peak_align,g434_align,g434_resolve,g434_matched_thermal,qumond_remap_fft,qumond_remap_source,paired_composite,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units,peak_uniform_force,peak_reference_aperture_evolution,g434_matched_density,lcdm_g434_mode_pairs}.py |tar xf -
sha256sum *.txt *.tsv job.sbatch reference.csv provenance/tools/*.py >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
env -u PYTHONOPTIMIZE -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_align.py "$seed"
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 sites.csv stats.csv >artifacts.sha256
echo "PARENT_FORCE_ALIGNMENT_$seed" >COMPLETE
