#!/bin/bash
#SBATCH --job-name=rar-out-images
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_images_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_images_%j.err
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
cmp "$0" <(show tools/rar_outer_images.sbatch)
out=$base/rar_outer_images_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Test annular support in registered H I images. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_outer_images.py >task.py
for name in mhongoose_dr3_screen rar_wallaby_mom0_geometry rar_wallaby_dr2_screen eso444_mhongoose_hi ddo154_hi_annuli; do
    show "tools/$name.py" >"$name.py"
done
show results/mhongoose_dr3_screen_inputs/targets.csv >targets.csv
show results/mhongoose_dr3_screen_inputs/files.csv >mh_files.csv
show results/mhongoose_dr3_screen_1765669/summary.csv >mh_ref.csv
show results/rar_wallaby_dr2_screen_1765059/screen.csv >screen.csv
show results/wallaby_dr2_mom0_inputs/files.csv >wa_files.csv
show results/rar_wallaby_common_mask_1765134/summary.csv >wa_ref.csv
show outer_imaging_plan_2026-12-21.md >plan.md
s4g=/home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv
echo "335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  $s4g" |sha256sum --strict --status -c -
sha256sum *.py *.txt job.sbatch *.csv plan.md "$s4g" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq OUTER_IMAGING_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt overview.csv pairs.csv masks.csv >artifacts.sha256
echo OUTER_IMAGING_VERIFIED >COMPLETE
