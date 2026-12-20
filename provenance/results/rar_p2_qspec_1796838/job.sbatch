#!/bin/bash
#SBATCH --job-name=rar-p2-qspec
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_qspec_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_qspec_%j.err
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
cmp "$0" <(show tools/rar_p2_qspec.sbatch)
out=$base/rar_p2_qspec_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind m11q transfer to WALLABY J124433. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
for dir in rar_p2_screen_1796478 rar_fire_qmass_1795685 rar_fire_qring_1796134 rar_fire_qtest_1795691;do
  path=$base/$dir
  cmp "$path/artifacts.sha256" <(show results/$dir/artifacts.sha256)
  (cd "$path";sha256sum --strict --status -c artifacts.sha256)
done
src=$base/rar_p2_screen_1796478
grep -Fxq SCREEN_VERIFIED "$src/COMPLETE"
(cd "$src";sha256sum --strict --status -c inputs.sha256)
for f in "$src"/*.py "$src"/{force.npz,bank.npz,operator.npz,screened.npz,DR1-draws.npz,DR1-contract.json,contributions.csv};do
  if [[ ${f##*/} != task.py ]];then ln -s "$f" .;fi
done
cp "$base"/rar_fire_qmass_1795685/{enclosed.npz,host.json} .
cp "$base"/rar_fire_qring_1796134/rings.npz .
cp "$base"/rar_fire_qtest_1795691/stellar.csv .
echo '6f745001c2526b5ed6ccfdce644fbbb3d28545487fe04d659f6945f2d38d3464  stellar.csv'|sha256sum --strict --status -c -
show tools/rar_p2_qspec.py >task.py
sha256sum *.py *.npz *.json *.csv revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq DONOR_SPECTRA_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt limits.csv rates.csv paired.csv scores.npz >artifacts.sha256
echo DONOR_SPECTRA_VERIFIED >COMPLETE
