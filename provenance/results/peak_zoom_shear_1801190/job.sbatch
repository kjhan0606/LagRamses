#!/bin/bash
#SBATCH --job-name=rar-octet-shear
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_shear_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_shear_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
parent=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $parent =~ ^[0-9]+$ ]]
source_dir=$base/analysis/peak_ellipsoid_overlap_$parent
out=$base/analysis/peak_zoom_shear_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 268435456
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show peak_zoom_shear.sbatch)
cp "$0" job.sbatch
show peak_zoom_shear.py >measure.py
show peak_source_compression.py >source_method.py
density=$base/analysis/peak_source_compression_1801169
grep -Fxq SOURCE_COMPRESSION_VERIFIED "$density/COMPLETE"
cmp "$density/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_source_compression_1801169/artifacts.sha256")
(cd "$density"; sha256sum --strict --status -c artifacts.sha256)
cp "$density/artifacts.sha256" density_artifacts.sha256
echo "$rev" >revision.txt
echo "$parent" >parent.txt
echo "Read initial force samples and write a JSON table. No simulation, snapshots or backups. 32 MiB allowance." >policy.txt
grep -Fxq INITIAL_FORCE_OVERLAP_VERIFIED "$source_dir/COMPLETE"
test ! -e "$source_dir/FAILED"
(cd "$source_dir";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$source_dir/artifacts.sha256" parent_artifacts.sha256
for item in peak_ellipsoid_overlap:task peak_ellipsoid_pair:pair peak_ellipsoid_sample:sample lcdm_g434_trace_density:lcdm_g434_trace_density lcdm_g434_displaced:lcdm_g434_displaced;do
    cmp "$source_dir/${item#*:}.py" <(show "${item%:*}.py")
done
/home/kjhan/miniconda3/bin/python -sB measure.py "$source_dir" "$density" >summary.json
sha256sum job.sbatch revision.txt parent.txt policy.txt parent_artifacts.sha256 density_artifacts.sha256 source_method.py measure.py summary.json >artifacts.sha256
echo ZOOM_SHEAR_VERIFIED >COMPLETE
