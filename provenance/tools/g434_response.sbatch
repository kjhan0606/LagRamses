#!/bin/bash
#SBATCH --job-name=rar-g434-response
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=18G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_response_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_response.sbatch)
out=$base/analysis/g434_response_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt 1073741824
echo "Read four existing gas snapshots only. Zero snapshots or backups. Allowance 1 GiB, free bytes $free." >policy.txt
hist=$base/analysis/g434_history_1792991
prior=$base/analysis/g434_growth_modes_1775005
for d in "$hist" "$prior";do
    (cd "$d"
     cmp artifacts.sha256 <(show "results/${d##*/}/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq G434_BOTH_HISTORIES_VERIFIED "$hist/COMPLETE"
grep -Fxq 'G434_GROWTH_MODES_VERIFIED late' "$prior/COMPLETE"
cp "$prior/positions.tsv" .
ln -s "$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap" mask
grep -F '  mask' "$prior/inputs.sha256" >inputs.sha256
args=()
for item in 1765622:00004 1765639:00005 1766352:00002 1774968:00003; do
    d=$base/runs/qumond_g434_sources_${item%:*}
    num=${item#*:}
    name=output_$num/data_$num.h5
    (cd "$d"
     grep -Fq "  $name" checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256)
    sha256sum "$d/checkpoint.sha256" "$d/output_$num/info_$num.txt" >>inputs.sha256
    args+=("$d/$name")
done
git -C "$repo" archive "$rev" -- provenance/tools/{g434_response,g434_resolve,g434_matched_thermal,g434_matched_velocity,g434_initial_velocity,g434_matched_density,lcdm_g434_mode_pairs,qumond_remap_fft,qumond_remap_source,paired_composite,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum job.sbatch revision.txt policy.txt positions.tsv provenance/tools/*.py "$hist/artifacts.sha256" "$prior/artifacts.sha256" >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/g434_response.py "${args[@]}" >response.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt response.json windows_{128,256}.tsv >artifacts.sha256
echo G434_COMPRESSION_RESPONSE_VERIFIED >COMPLETE
