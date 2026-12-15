#!/bin/bash
#SBATCH --job-name=ngc1744-extended
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_extended_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_extended_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_extended.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ngc1744_extended_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'NGC 1744 isothermal pattern. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
beam=provenance/results/ngc1744_hi_1737671/measured/summary.json
git -C "$repo" archive "$rev" provenance/tools "$beam" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
parent(){
    (cd "$base/$1"; grep -Fxq "$2" COMPLETE; sha256sum -c --status artifacts.sha256)
    sha256sum "$base/$1/artifacts.sha256" >> parents.sha256
}
parent ngc1744_pattern_1757722 NGC1744_PATTERN_COMPLETE
parent ngc1744_centres_1751479 NGC1744_CENTRES_COMPLETE
parent ngc1744_centre_grids_1751504 NGC1744_CENTRE_GRIDS_COMPLETE
parent ngc1744_disc_1751472 NGC1744_HI_DISC_COMPLETE
parent ngc1744_annulus_1757684 NGC1744_ANNULUS_COMPLETE
sha256sum "$repo/$beam" >> parents.sha256
cmp "$beam" "$repo/$beam"
git -C "$repo" show 180b97ecf6bc964f1baaae7e0681dbfaf759e5ee:provenance/tools/rar_annulus.py | sed 's/extra_force=None)/extra_force=None,pattern=10.,damping=.5)/;s/drag=\.5\*/drag=damping*/;s/-10\*r/-pattern*r/g' | cmp - provenance/tools/rar_annulus.py
srun --ntasks=1 --cpus-per-task=3 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ngc1744_pattern.py "$base" "$beam" products 18 > evolution.txt
for f in checks rings summary; do
    awk -F, 'NR==1 || ($1!="" && (FILENAME ~ /checks/ ? $4 : $3)+0<=90)' "products/$f.csv" | cmp - "$base/ngc1744_pattern_1757722/products/$f.csv"
done
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ngc1744_histories.py products decisions 18 > summary.txt
mv decisions/*.csv products/
sha256sum evolution.txt >> parents.sha256
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_EXTENDED_COMPLETE > COMPLETE
