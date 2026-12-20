#!/bin/bash
#SBATCH --job-name=rar-p2-hcontrast
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hcontrast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hcontrast_%j.err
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
cmp "$0" <(show tools/rar_p2_hcontrast.sbatch)
out=$base/rar_p2_hcontrast_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind three-halo transfer to WALLABY J124433. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
for dir in rar_p2_halos_1796883 rar_p2_screen_1796478 rar_fire_qmass_1795685 rar_fire_profile_1795254 rar_fire_profile_1795255 rar_p2_qspec_1796838 rar_fire_qtest_1795691;do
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
for pair in i:1795254 e:1795255; do
  profile=$base/rar_fire_profile_${pair#*:}
  cp "$profile/enclosed.npz" "m11${pair%:*}.npz"
  cp "$profile/host.json" "m11${pair%:*}.json"
done
cp "$base/rar_p2_qspec_1796838/scores.npz" check.npz
cp "$base"/rar_fire_qtest_1795691/stellar.csv .
echo '6f745001c2526b5ed6ccfdce644fbbb3d28545487fe04d659f6945f2d38d3464  stellar.csv'|sha256sum --strict --status -c -
show tools/rar_p2_halos.py >task.py
show tools/rar_p2_hcontrast.py >contrast.py
cp "$base/rar_p2_halos_1796883/scores.npz" previous.npz
sha256sum *.py *.npz *.json *.csv revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py contrast >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HALO_TRANSFER_VERIFIED progress.txt
cmp rates.csv "$base/rar_p2_halos_1796883/rates.csv"
cmp limits.csv "$base/rar_p2_halos_1796883/limits.csv"
grep -Fxq HALO_CONTRAST_VERIFIED progress.txt
sha256sum task.py contrast.py structure.csv delta.npz job.sbatch revision.txt policy.txt inputs.sha256 progress.txt limits.csv rates.csv replay.csv scores.npz >artifacts.sha256
echo HALO_CONTRAST_VERIFIED >COMPLETE
