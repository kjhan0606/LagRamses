#!/bin/bash
#SBATCH --job-name=rar-fire-expand
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_expand_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_expand_%j.err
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
cmp "$0" <(show tools/rar_fire_expand.sbatch)
out=$base/rar_fire_expand_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 public z=0 gas and stellar velocity analysis. One derived 20 kpc aperture. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_native.py >task.py
show results/rar_fire_probe_1795236/ranges.tsv >probe.tsv
show results/rar_fire_probe_1795236/remote.py >remote.py
name=$2
case "$name" in
    m11h) profile=1795256 ;;
    m11d) profile=1795257 ;;
    m11b) profile=1795258 ;;
    *) exit 2 ;;
esac
for ext in host.json enclosed.npz;do
    show results/rar_fire_profile_${profile}/$ext >${name}_$ext
done
sha256sum *.py *_host.json *_enclosed.npz probe.tsv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$name" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq NATIVE_APERTURES_VERIFIED progress.txt
sha256sum task.py remote.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt *_ranges.tsv *_summary.json *_native.npz >artifacts.sha256
echo NATIVE_APERTURES_VERIFIED >COMPLETE
