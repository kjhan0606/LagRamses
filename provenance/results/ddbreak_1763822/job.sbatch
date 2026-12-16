#!/bin/bash
#SBATCH --job-name=rar-ddbreak
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddbreak_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddbreak_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddbreak.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ddbreak_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
ref=provenance/results
old=$ref/ddjointmass_1763220
wide=$ref/ddwide_1763231
git -C "$repo" archive "$rev" "$wide"/{scan.csv,artifacts.sha256} provenance/tools/{ddbreak,ddflarefit,ddcap,ddflare,ngc2403_fr02_periodic_boxes,analyze_qumond_spherical_reference,ddwork,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py "$old"/{fits.csv,curves.csv,artifacts.sha256} "$ref"/ddo154_fixed_source_inputs_20261202/{star_profile_code.dat,hi_profile_code.dat,source_contract.json} | tar -xf -
(cd "$old"; sha256sum -c --ignore-missing artifacts.sha256)
(cd "$wide"; sha256sum -c --ignore-missing artifacts.sha256)
cp "$wide"/scan.csv .
cp "$old"/{fits.csv,curves.csv} .
cp "$ref"/ddo154_fixed_source_inputs_20261202/{star_profile_code.dat,hi_profile_code.dat,source_contract.json} .
mv star_profile_code.dat original.dat
for entry in ddflare_1763313/forces.csv ddflarefit_1763421/fits_new.csv; do
    p="$ref/${entry%/*}"
    git -C "$repo" archive "$rev" "$ref/$entry" "$p/artifacts.sha256" | tar -xf -
    (cd "$p"; sha256sum -c --ignore-missing artifacts.sha256)
done
cp "$ref/ddflare_1763313/forces.csv" .
cp "$ref/ddflarefit_1763421/fits_new.csv" old_fits.csv
sha256sum *.csv *.dat source_contract.json > parents.sha256
export MPLCONFIGDIR="$root/mpl" PYTHONOPTIMIZE=0
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddbreak.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 star_profile_code.dat fields.csv grid.csv summary.csv comparison.csv fits_new.csv speeds.csv > artifacts.sha256
echo DDBREAK_COMPLETE > COMPLETE
