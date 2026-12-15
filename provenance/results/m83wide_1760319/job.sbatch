#!/bin/bash
#SBATCH --job-name=rar-m83wide
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/m83wide_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/m83wide_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/m83wide.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/m83wide_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/m83wide.py provenance/tools/lvhis_na.py provenance/results/{lvhis_na_1759984/{screen,rings},m83_1759947/screen}.csv | tar -xf -
input=/home/kjhan/BackUP/rar/data/lvhis_m83
printf '%s\n' "79add0b6076cec373e0345dedf0d693d6002abaf7e9b87bb3d67f898d124549e  $input/NGC5236.1fx2a_noclean_fin.dat" \
"5b46306010438d468703d67438476310da822ae06bf5d10e42dd10535e7105c2  $input/NGC_5236_NA_MOM0_THINGS.FITS" \
"d451eb3a6971e40529b0c8f5cf6e9c934e28f99c1255797eac9f4053a74c2b48  $input/NGC_5236_RO_MOM0_THINGS.FITS" > parents.sha256
sha256sum -c --status parents.sha256
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/m83wide.py "$input" > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.txt screen.csv rings.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo M83WIDE_COMPLETE > COMPLETE
