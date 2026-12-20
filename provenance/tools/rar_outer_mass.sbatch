#!/bin/bash
#SBATCH --job-name=rar-out-mass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_mass_%j.err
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
cmp "$0" <(show tools/rar_outer_mass.sbatch)
out=$base/rar_outer_mass_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Baryonic forces in NGC 1672 and ESO 362-G011 from imaging only. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_outer_mass.py >task.py
root=/home/kjhan/BackUP/rar/data
inp=provenance/results/mhongoose_dr3_screen_inputs
git -C "$repo" archive "$rev" provenance/tools "$inp" |tar xf -
show results/mhongoose_scaled_1775143/eso362.csv >eso.csv
show results/mhongoose_scaled_1775143/eso362.sha256 >eso.sha256
show results/mhongoose_scaled_light_1775158/light.json >light.json
show results/mhongoose_ngc1672_outer_1766068/light.json >reference.json
show results/mhongoose_dr3_screen_1765669/summary.csv >mh_ref.csv
show results/rar_outer_images_1798718/pairs.csv >pairs.csv
show results/rar_outer_images_1798718/masks.csv >masks.csv
for f in hi:1775501 infrared:1775522 phangs:1775503;do
    show results/ngc1672_outer_summary_1775523/${f#*:}/forces.csv >"${f%:*}.csv"
done
(cd "$root/mhongoose/dr3_s4g";sha256sum --strict --status -c "$out/$inp/s4g.sha256")
(cd "$root/mhongoose/dr3_eso362";sha256sum --strict --status -c "$out/eso.sha256")
(cd "$root/phangs_alma/ngc1672";sha256sum --strict --status -c "$out/$inp/ngc1672_co.sha256")
sha256sum *.py *.txt job.sbatch *.csv *.json eso.sha256 provenance/tools/*.py "$inp/"*.csv "$inp/"*.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_outer_mass.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq OUTER_MASS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt profiles.csv counts.csv scans.csv >artifacts.sha256
echo OUTER_MASS_VERIFIED >COMPLETE
