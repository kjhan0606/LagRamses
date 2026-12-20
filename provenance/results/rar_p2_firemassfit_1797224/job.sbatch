#!/bin/bash
#SBATCH --job-name=rar-p2-firemassfit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firemassfit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firemassfit_%j.err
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
cmp "$0" <(show tools/rar_p2_firemassfit.sbatch)
out=$base/rar_p2_firemassfit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Native FIRE apertures. Ring selection and diagnostics. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
ref=$base/rar_fire_nativerar_1797026
for dir in "$base"/rar_fire_expand_1797057 "$ref";do
    for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/${dir##*/}/$h.sha256);done
    (cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$ref"/{reference.py,stencil.py,native.py} .
show results/rar_fire_extended_1797098/extended.csv >extended.csv
show results/rar_fire_pairs_1797124/differences.csv >differences.csv
src=$base/rar_fire_response_1797108
cmp "$src/artifacts.sha256" <(show results/rar_fire_response_1797108/artifacts.sha256)
(cd "$src";grep -Fxq FIRE_RESPONSE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
ln -s "$src"/response.npz .
show results/rar_fire_response_1797108/index.csv >index.csv
show results/rar_fire_pairs_1797124/candidates.csv >candidates.csv
show results/rar_fire_compare_1797080/force_checks.csv >force_checks.csv
cmp extended.csv "$base/rar_fire_extended_1797098/extended.csv"
for dir in "$base"/rar_fire_expand_1797057;do
    grep -Fxq NATIVE_APERTURES_VERIFIED "$dir/COMPLETE"
    ln -s "$dir"/m11?_native.npz .
done
show tools/rar_p2_firemassfit.py >task.py
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MASS_NORMALIZATION_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt profiles.csv matches.csv limits.csv robust.csv >artifacts.sha256
echo MASS_NORMALIZATION_VERIFIED >COMPLETE
