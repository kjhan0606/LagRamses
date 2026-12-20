#!/bin/bash
#SBATCH --job-name=rar-p2-controlsky
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_controlsky_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_controlsky_%j.err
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
cmp "$0" <(show tools/rar_p2_controlsky.sbatch)
out=$base/rar_p2_controlsky_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
for t in rar_wallaby_dr2_screen rar_wallaby_mom0_geometry;do show tools/$t.py >$t.py;done
show results/rar_wallaby_dr2_screen_1765059/screen.csv >screen.csv
show results/wallaby_dr2_standard_mom0_inputs/files.csv >low.csv
show results/wallaby_dr2_mom0_inputs/files.csv >high.csv
src=$base/rar_p2_map_transfer_1795190
show results/rar_p2_map_transfer_1795190/inputs.sha256 |grep -E '  DR1_(mom|targets)[.]csv$' >source.sha256
test "$(wc -l <source.sha256)" = 2
cp "$src"/{DR1_mom.csv,DR1_targets.csv} .
sha256sum --strict --status -c source.sha256
show results/wallaby_dr2_morphology_inputs/morphology.csv >morphology.csv
show results/rar_p2_pairsky_1796819/transfer.csv >original.csv
show results/rar_p2_pairsky_1796819/rings.csv >original_rings.csv
show tools/rar_p2_controlsky.py >task.py
sha256sum *.py *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256 maps.sha256
grep -Fxq MATCHED_MOM0_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 maps.sha256 progress.txt identities.csv transfer.csv rings.csv >artifacts.sha256
echo MATCHED_MOM0_VERIFIED >COMPLETE
