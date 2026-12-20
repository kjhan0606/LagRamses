#!/bin/bash
#SBATCH --job-name=rar-p2-firebank
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:35:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firebank_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firebank_%j.err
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
cmp "$0" <(show tools/rar_p2_firebank.sbatch)
out=$base/rar_p2_firebank_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Six FIRE profiles across seven WALLABY fields. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
for dir in rar_p2_screen_1796478 rar_fire_qmass_1795685 rar_fire_profile_1795254 rar_fire_profile_1795255 rar_fire_profile_1795256 rar_fire_profile_1795257 rar_fire_profile_1795258;do
  path=$base/$dir
  cmp "$path/artifacts.sha256" <(show results/$dir/artifacts.sha256)
  (cd "$path";sha256sum --strict --status -c artifacts.sha256)
done
src=$base/rar_p2_screen_1796478
grep -Fxq SCREEN_VERIFIED "$src/COMPLETE"
(cd "$src";sha256sum --strict --status -c inputs.sha256)
for f in "$src"/*.py "$src"/{force.npz,bank.npz,operator.npz,screened.npz,DR1-draws.npz,DR1-contract.json,DR2H-draws.npz,DR2H-contract.json,contributions.csv,selection.csv};do
  if [[ ${f##*/} != task.py ]];then ln -s "$f" .;fi
done
cp "$base"/rar_fire_qmass_1795685/enclosed.npz m11q.npz
cp "$base"/rar_fire_qmass_1795685/host.json m11q.json
for pair in i:1795254 e:1795255 h:1795256 d:1795257 b:1795258; do
  profile=$base/rar_fire_profile_${pair#*:}
  cp "$profile/enclosed.npz" "m11${pair%:*}.npz"
  cp "$profile/host.json" "m11${pair%:*}.json"
done
for tag in DR1 DR2H;do
  if [[ $tag == DR1 ]];then sps=rar_p2_wallaby_sps_1769118;srcpred=rar_p2_wallaby_nfw_1769197
  else sps=rar_p2_dr2h_sps_1773341;srcpred=rar_p2_dr2h_predict_1773349; fi
  show results/$sps/stellar_mass_summary.csv >"${tag}_stellar.csv"
  digest=$(show results/$srcpred/inputs.sha256 |awk '/stellar_mass_summary.csv$/{print $1}')
  [[ $digest =~ ^[0-9a-f]{64}$ ]]
  echo "$digest  ${tag}_stellar.csv" |sha256sum --strict --status -c -
done
show tools/rar_p2_firebank.py >task.py
sha256sum *.py *.npz *.json *.csv revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_BANK_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt limits.csv pairs.csv check.csv spectra.npz >artifacts.sha256
echo FIRE_BANK_VERIFIED >COMPLETE
