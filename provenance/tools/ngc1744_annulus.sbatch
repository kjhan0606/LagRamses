#!/bin/bash
#SBATCH --job-name=ngc1744-annulus
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_annulus_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_annulus_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_annulus.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ngc1744_annulus_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'NGC 1744 isothermal annulus. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
beam=provenance/results/ngc1744_hi_1737671/measured/summary.json
git -C "$repo" archive "$rev" provenance/tools "$beam" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
sky=$base/ngc1744_sky_1751511
gas=$base/ngc1744_disc_1751472
(cd "$sky"; grep -Fxq NGC1744_SKY_COMPLETE COMPLETE; grep -Fxq 5c50e340811cc9a6f196c3ab52d4a3608aebf4fe revision.txt; sha256sum -c --status artifacts.sha256)
(cd "$gas"; grep -Fxq NGC1744_HI_DISC_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
old=$base/ngc1744_harmonics_1757653
(cd "$old"; grep -Fxq NGC1744_HARMONICS_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
sha256sum "$old/products/fits.csv" "$sky/artifacts.sha256" "$gas/artifacts.sha256" "$repo/$beam" > parents.sha256
cmp "$beam" "$repo/$beam"
git -C "$repo" show a729381d3e02ba76e52e85c6ff49dd50833ba1cc:provenance/tools/ddo133_tracer.py | sed -n '10,150p' | sed 's/\*,min_steps/*,KPC,SINE,RINGS,min_steps/;s/extra_force=None)/extra_force=None,pattern=10.,damping=.5)/;s/drag=\.5\*/drag=damping*/;s/-10\*r/-pattern*r/g' | cmp - <(tail -n +4 provenance/tools/rar_annulus.py)
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ngc1744_annulus.py "$sky/products" "$gas/measured/r00_t00.npz" "$beam" "$old/products/fits.csv" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_ANNULUS_COMPLETE > COMPLETE
