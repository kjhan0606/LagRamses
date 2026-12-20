#!/bin/bash
#SBATCH --job-name=rar-p2-comb
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_comb_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_comb_%j.err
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
cmp "$0" <(show tools/rar_p2_comb.sbatch)
out=$base/rar_p2_comb_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_radial_1796188
cmp "$src/artifacts.sha256" <(show results/rar_p2_radial_1796188/artifacts.sha256)
(cd "$src";grep -Fxq RADIAL_SEPARATION_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{DR1_targets.csv,DR1_flux.csv,DR2H_targets.csv,DR2H_meta.csv,selection.csv,rates.csv,controls.csv,signals.npz} .
for a in rar_p2_wallaby_nfw_1769197 rar_p2_dr2h_predict_1773349;do
    show results/$a/halo_summary.csv >"$a.csv"
done
show tools/rar_p2_comb.py >task.py
sha256sum task.py *.csv *.npz revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq CONDITIONAL_BOUND_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt contributions.csv joint.csv >artifacts.sha256
echo CONDITIONAL_BOUND_VERIFIED >COMPLETE
