#!/bin/bash
#SBATCH --job-name=rar-short-law
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=14G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_law_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_law_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == reference || $mode == paired ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_short_law.sbatch)
root=$base/analysis/peak_short_law_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "$mode gravity comparison. Read only. No snapshots or backups. Allow 1 GiB for statistics." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir -p full cut start/{full,cut}
ln -s "$base/runs/peak_reference_epoch_1781089" full/q
ln -s "$base/runs/peak_reference_epoch_1781202" full/l
ln -s "$base/runs/peak_reference_newton_1790987" full/n
ln -s "$base/runs/peak_reference_gate_1781075" start/full/q
ln -s "$base/runs/peak_reference_newton_1790980" start/full/n
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  full/q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  full/l/artifacts.sha256
f97953423f5bf21ac6f2d207f0d0e589dce6d51c35fc1a92f5c88c6f76b48113  full/n/artifacts.sha256' |sha256sum --strict --status -c -
compare_pair(){
    local dir=$1
    cmp "$dir/n/effective.nml" <(sed 's/^ use_mond=.true.$/ use_mond=.false./' "$dir/q/effective.nml")
    cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' "$dir/n/inputs.sha256") <(grep -E '  (ic8/|ssp/|ramses_final3d$)' "$dir/q/inputs.sha256")
}
for b in q n;do
    ln -s "$base/runs/peak_short_1794801_${b}_gate" "start/cut/$b"
    for tag in full cut;do
        d=start/$tag/$b
        name=$(basename "$(readlink "$d")")
        cmp "$d/artifacts.sha256" <(show "results/$name/artifacts.sha256")
        (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256
            if [[ $tag == cut ]];then sha256sum --strict --status -c products.sha256;fi)
        sha256sum "$d"/{artifacts.sha256,rank_0.log} >>inputs.sha256
    done
done
compare_pair start/full
compare_pair start/cut
compare_pair full
for b in q l n;do
    (cd "full/$b";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "full/$b"/{artifacts.sha256,inputs.sha256} >>inputs.sha256
    if [[ $mode == paired ]];then
        d=$base/runs/peak_short_1794801_${b}_epoch
        ln -s "$d" "cut/$b"
        (cd "$d";grep -Fxq "SHORT_EPOCH_VERIFIED $b" COMPLETE
            sha256sum --strict --status -c inputs.sha256 artifacts.sha256 products.sha256)
        cmp "$d/effective.nml" "full/$b/effective.nml"
        cmp "$d/ramses_final3d" "full/$b/ramses_final3d"
        sha256sum "$d"/{artifacts.sha256,products.sha256,inputs.sha256,jobid.txt} >>inputs.sha256
    fi
done
if [[ $mode == paired ]];then compare_pair cut;fi
for name in peak_short_law peak_parent_spectra peak_reference_aperture_evolution g434_matched_density lcdm_g434_mode_pairs rar_zoom_source analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show "tools/$name.py" >"$name.py"
done
show results/peak_reference_zoom_1781057/pilot.tsv >pilot.tsv
show results/peak_zoom_sites_1774962/catalog.tsv >catalog.tsv
show results/peak_parent_gravity_gap_1791018/sites.csv >old_sites.csv
show results/peak_parent_gravity_gap_1791018/bands.csv >old_bands.csv
sha256sum job.sbatch policy.txt revision.txt *.tsv old_*.csv *.py >>inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -IsB peak_short_law.py "$mode"
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 peak_short_law.py sites.csv gravity.csv initial_force.csv >artifacts.sha256
if [[ $mode == paired ]];then sha256sum interaction.csv >>artifacts.sha256;fi
echo "PEAK_LAW_MEASURED_$mode" >COMPLETE
