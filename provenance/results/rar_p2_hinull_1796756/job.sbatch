#!/bin/bash
#SBATCH --job-name=rar-p2-hinull
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hinull_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hinull_%j.err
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
cmp "$0" <(show tools/rar_p2_hinull.sbatch)
out=$base/rar_p2_hinull_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_bank_1796357
cmp "$src/artifacts.sha256" <(show results/rar_p2_bank_1796357/artifacts.sha256)
(cd "$src";grep -Fxq BLIND_BANK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{bank.npz,checks.csv} .
ref=$base/rar_p2_screen_1796478
cmp "$ref/artifacts.sha256" <(show results/rar_p2_screen_1796478/artifacts.sha256)
(cd "$ref";grep -Fxq SCREEN_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$ref"/screened.npz .
beam=$base/rar_p2_beam_1796686
orig=$base/rar_p2_beamfit_1796703
for id in rar_p2_beam_1796686 rar_p2_subbeam_1796683;do
    cmp "$base/$id/artifacts.sha256" <(show results/$id/artifacts.sha256)
    (cd "$base/$id";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq BEAM_MIXTURES_VERIFIED "$beam/COMPLETE"
grep -Fxq INTRABEAM_TEST_VERIFIED "$orig/COMPLETE"
grep -Fxq 1be8e8fd50f15d38178705a6c2f091ec026b659f "$orig/revision.txt"
cmp "$orig/task.py" <(show tools/rar_p2_beamfit.py)
cmp "$orig/job.sbatch" <(show tools/rar_p2_beamfit.sbatch)
(cd "$orig";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$base"/rar_p2_subbeam_1796683/conditional.npz .
cp "$beam"/mixtures.npz .
cp "$orig"/scores.npz original.npz
cp "$orig"/rates.csv original.csv
show tools/rar_p2_stress.py >stress.py
show tools/rar_p2_tilt.py >tilt_source.py
sed '/^bank = /,$d' tilt_source.py >tilt.py
held=$base/rar_p2_freehi_1796717
cmp "$held/artifacts.sha256" <(show results/rar_p2_freehi_1796717/artifacts.sha256)
(cd "$held";grep -Fxq BEAM_FITS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$held"/scores.npz held.npz
cp "$held"/rates.csv held.csv
show results/rar_p2_gain_1796469/sites.csv >sites.csv
show tools/rar_p2_hinull.py >task.py
sha256sum *.py *.npz *.csv "$beam/artifacts.sha256" "$orig/artifacts.sha256" revision.txt job.sbatch policy.txt "$src/artifacts.sha256" "$ref/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HI_PROJECTION_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rates.csv geometry.csv projected.npz >artifacts.sha256
echo HI_PROJECTION_VERIFIED >COMPLETE
