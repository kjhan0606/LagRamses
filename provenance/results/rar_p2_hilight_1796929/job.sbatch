#!/bin/bash
#SBATCH --job-name=rar-p2-hilight
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hilight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hilight_%j.err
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
cmp "$0" <(show tools/rar_p2_hilight.sbatch)
out=$base/rar_p2_hilight_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
beam=$base/rar_p2_beam_1796686
ref=$base/rar_p2_hcontrast_1796903
ring=$base/rar_p2_subbeam_1796683
for dir in "$beam" "$ref" "$ring";do
  for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/${dir##*/}/$h.sha256);done
  (cd "$dir";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
for x in "$beam"/{DR1_counts,DR2H_counts,DR1_images,DR*.csv,*.py,*.json,*.npz,selection.csv,rings.csv,summary.csv,fields.csv,contributions.csv,response.csv,contrast.csv,sampling.csv};do
    [[ ${x##*/} == task.py ]] || ln -s "$x" .
done
ln -s "$beam"/task.py beam.py
ln -s "$ring"/conditional.npz .
sed '/^ops = np.load/,$d' "$ring"/task.py >annular.py
cp "$ref"/{enclosed.npz,host.json,m11i.json,m11i.npz,m11e.json,m11e.npz,stellar.csv} .
show results/rar_p2_dr2h_sps_1773341/stellar_mass_summary.csv >stellar2.csv
show tools/rar_p2_hilight.py >task.py
sha256sum *.py *.npz *.json *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HALO_LIGHT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt support.csv halo.npz >artifacts.sha256
echo HALO_LIGHT_VERIFIED >COMPLETE
