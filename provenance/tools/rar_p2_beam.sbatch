#!/bin/bash
#SBATCH --job-name=rar-p2-beam
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_beam_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_beam_%j.err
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
cmp "$0" <(show tools/rar_p2_beam.sbatch)
out=$base/rar_p2_beam_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_map_transfer_1795190
cmp "$src/artifacts.sha256" <(show results/rar_p2_map_transfer_1795190/artifacts.sha256)
(cd "$src";grep -Fxq BLIND_MAP_TRANSFER_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for f in DR1_counts DR2H_counts DR1_images;do ln -s "$src/$f" .;done
cp "$src"/{DR*.csv,rings.csv,summary.csv,fields.csv,*.py} .
show tools/rar_p2_beam.py >task.py
py=/home/kjhan/miniconda3/bin/python
parent=$base/rar_p2_seven_1796178
(cd "$parent";grep -Fxq SEVEN_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$parent/task.py" <(show tools/rar_p2_seven.py)
cmp "$parent/job.sbatch" <(show tools/rar_p2_seven.sbatch)
cp "$parent"/{selection.csv,force.npz} .
for label in DR1 DR2H;do
   if [[ $label == DR1 ]];then a=rar_p2_wallaby_nfw_1769197;else a=rar_p2_dr2h_predict_1773349;fi
   for file in draws.npz contract.json;do
       hash=$(show results/$a/artifacts.sha256|awk -v name="$file" '$2==name{print $1}')
       [[ $hash =~ ^[a-f0-9]{64}$ ]]
       ln -s "$base/$a/$file" "$label-$file"
       echo "$hash  $label-$file" >>pin.sha256
   done
done
sha256sum --strict --status -c pin.sha256
show tools/rar_fire_transfer.py >fixed.py
show tools/rar_paper2_wallaby_mock_velocity.py >instrument.py
show results/rar_fire_qpair_1795739/paired.json >previous.json
show results/rar_fire_qcontrast_1796144/contrast.csv >contrast.csv
show results/rar_fire_qresol_1796153/sampling.csv >sampling.csv
ref=$base/rar_p2_radial_1796188
cmp "$ref/artifacts.sha256" <(show results/rar_p2_radial_1796188/artifacts.sha256)
(cd "$ref";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$ref"/signals.npz .
cp "$ref/task.py" radial.py
show tools/rar_p2_lines.py >lines.py
show results/rar_p2_comb_1796219/contributions.csv >contributions.csv
for f in rar_p2_gain_1796469 rar_p2_bank_1796357;do
  loc=$base/$f
  cmp "$loc/artifacts.sha256" <(show results/$f/artifacts.sha256)
  (cd "$loc";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
cp "$base"/rar_p2_gain_1796469/{operator.npz,response.csv} .
cp "$base"/rar_p2_bank_1796357/bank.npz .
show tools/rar_p2_bank.py >bank.py
ref=$base/rar_p2_screen_1796478
cmp "$ref/artifacts.sha256" <(show results/rar_p2_screen_1796478/artifacts.sha256)
(cd "$ref";grep -Fxq SCREEN_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$ref"/screened.npz .
sha256sum *.py *.csv *.json *.npz pin.sha256 job.sbatch revision.txt policy.txt "$parent/artifacts.sha256" >inputs.sha256
"$py" -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq BEAM_MIXTURES_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 pin.sha256 progress.txt checks.csv mixtures.csv mixtures.npz >artifacts.sha256
echo BEAM_MIXTURES_VERIFIED >COMPLETE
