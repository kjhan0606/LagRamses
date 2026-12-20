#!/bin/bash
#SBATCH --job-name=rar-p2-firebeamtest
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firebeamtest_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firebeamtest_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_firebeamtest.sbatch)
out=$base/rar_p2_firebeamtest_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Native FIRE apertures. Ring selection and diagnostics. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
ref=$base/rar_fire_nativerar_1797026
for dir in "$base"/rar_fire_expand_{1797055,1797056,1797057} "$ref";do
    for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/${dir##*/}/$h.sha256);done
    (cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$ref"/{reference.py,stencil.py,native.py} .
show results/rar_fire_morefield_1797072/rings.csv >rings.csv
show results/rar_fire_regularity_1797071/projected.csv >projected.csv
show results/rar_fire_compare_1797080/comparisons.csv >comparisons.csv
show results/rar_fire_compare_1797080/force_checks.csv >force_checks.csv
cmp rings.csv "$base/rar_fire_morefield_1797072/rings.csv"
for dir in "$base"/rar_fire_expand_{1797055,1797056,1797057};do
    grep -Fxq NATIVE_APERTURES_VERIFIED "$dir/COMPLETE"
    ln -s "$dir"/m11?_native.npz .
done
show tools/rar_p2_firebeamtest.py >task.py
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq BEAM_GEOMETRY_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt views.csv summary.csv rings_out.csv >artifacts.sha256
echo BEAM_GEOMETRY_VERIFIED >COMPLETE
