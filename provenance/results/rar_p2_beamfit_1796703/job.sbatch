#!/bin/bash
#SBATCH --job-name=rar-p2-beamfit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_beamfit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_beamfit_%j.err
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
cmp "$0" <(show tools/rar_p2_beamfit.sbatch)
out=$base/rar_p2_beamfit_$SLURM_JOB_ID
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
for target in rar_p2_maptest_1796509 rar_p2_subbeam_1796683;do
    path=$base/$target
    cmp "$path/artifacts.sha256" <(show results/$target/artifacts.sha256)
    (cd "$path";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq CONDITIONAL_RESPONSE_VERIFIED "$path/COMPLETE"
cp "$path/conditional.npz" .
cp "$base/rar_p2_maptest_1796509/scores.npz" previous.npz
show tools/rar_p2_stress.py >stress.py
show tools/rar_p2_tilt.py >tilt_source.py
sed '/^bank = /,$d' tilt_source.py >tilt.py
show tools/rar_p2_beamfit.py >task.py
sha256sum *.py bank.npz screened.npz conditional.npz previous.npz checks.csv revision.txt job.sbatch policy.txt "$src/artifacts.sha256" "$ref/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq INTRABEAM_TEST_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rates.csv scores.npz >artifacts.sha256
echo INTRABEAM_TEST_VERIFIED >COMPLETE
