#!/bin/bash
#SBATCH --job-name=ddo133-beamgap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_beamgap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_beamgap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_beamgap.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_beamgap_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'DDO 133 paired static forces only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_bendcov_1757093/products/contrast.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
prior=$base/ddo133_beamforce_1757387
(cd "$prior"; grep -Fxq DDO133_BEAMFORCE_COMPLETE COMPLETE; grep -Fxq 200849b98dc9aa4f2c84e0b88847eb027c40d6aa revision.txt; sha256sum -c --status artifacts.sha256)
echo "cef32052a3b6848766989263534e18616127e42d5e0b66f242a20e67d476752a  $base/ddo133_mass_1753409_5/products/planes.npz" > parents.sha256
echo "c1d970b8227657c7c3a50b914eac9dc27ca9d407396f805417629a2779e2083b  $base/ddo133_mass_1753409_7/products/planes.npz" >> parents.sha256
sha256sum "$prior"/products/*.npz provenance/results/ddo133_bendcov_1757093/products/contrast.csv >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_beamgap.py "$base" "$prior/products" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_BEAMGAP_COMPLETE > COMPLETE
