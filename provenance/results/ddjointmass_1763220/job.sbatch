#!/bin/bash
#SBATCH --job-name=rar-ddjointmass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddjointmass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddjointmass_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddjointmass.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ddjointmass_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{ddjointmass,ddimit,ddwork,ngc2403_fr02_periodic_boxes,analyze_qumond_spherical_reference,rar_halo_core,ddslope,ddshape,ddmock,ddrefit,ddo154_sky,ddo154_moments,ddo154_cube_noise,ddo154_ring_noise,ddo154_hi_annuli,ddo154_response,ddo154_noise_direction,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py provenance/results/ddimit_1762729/fits.csv | tar -xf -
ref=provenance/results
git -C "$repo" show "$rev:$ref/ddo154_force_grid_1749741/profile.json" > profile.json
git -C "$repo" show "$rev:$ref/ddo154_photometric_halo_20261203/summary.json" > halo.json
git -C "$repo" show "$rev:$ref/rar_core_time_1759945/profiles/photometry.txt" > photometry.txt
for file in hi_profile_code.dat star_profile_code.dat source_contract.json; do
    git -C "$repo" show "$rev:$ref/ddo154_fixed_source_inputs_20261202/$file" > "$file"
done
cp "$ref/ddimit_1762729/fits.csv" original.csv
sha256sum *.json *.dat photometry.txt original.csv > parents.sha256
export MPLCONFIGDIR="$root/mpl" PYTHONOPTIMIZE=0
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddjointmass.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 fits.csv curves.csv > artifacts.sha256
echo DDJOINTMASS_COMPLETE > COMPLETE
