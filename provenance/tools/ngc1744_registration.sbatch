#!/bin/bash
#SBATCH --job-name=ngc1744-registration
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_registration_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_registration_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_registration.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ngc1744_registration_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'NGC 1744 crossed registration, packed maps and planes only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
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
parent ngc1744_centres_1751479 NGC1744_CENTRES_COMPLETE
parent ngc1744_centre_grids_1751504 NGC1744_CENTRE_GRIDS_COMPLETE
parent ngc1744_disc_1751472 NGC1744_HI_DISC_COMPLETE
parent ngc1744_annulus_1757684 NGC1744_ANNULUS_COMPLETE
sha256sum "$repo/$beam" >> parents.sha256
cmp "$beam" "$repo/$beam"
parent ngc1744_light_1751170 NGC1744_STELLAR_PHOTOMETRY_COMPLETE
parent ngc1744_memory_1759145 NGC1744_MEMORY_COMPLETE
parent ngc1744_inertial_1759139 NGC1744_INERTIAL_COMPLETE
parent ngc1744_offset_1759196 NGC1744_OFFSET_COMPLETE
parent ngc1744_limit_1759223 NGC1744_LIMIT_COMPLETE
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ngc1744_registration.py "$base" "$beam" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_REGISTRATION_COMPLETE > COMPLETE
