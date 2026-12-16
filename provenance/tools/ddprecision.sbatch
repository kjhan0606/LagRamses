#!/bin/bash
#SBATCH --job-name=rar-ddprecision
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddprecision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddprecision_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddprecision.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ddprecision_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{ddprecision,ddcappower,rar_halo_core,ddslope,ddshape,ddmock,ddrefit,ddo154_sky,ddo154_moments,ddo154_cube_noise,ddo154_ring_noise,ddo154_hi_annuli,ddo154_response,ddo154_noise_direction,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py provenance/results/ddo154_aw605_cubes/inputs.sha256 | tar -xf -
maps=/home/kjhan/BackUP/rar/data/littlethings/ddo154
sed "s|  DDO|  $maps/DDO|" provenance/results/ddo154_aw605_cubes/inputs.sha256 > parents.sha256
sha256sum -c --status parents.sha256
git -C "$repo" show "$rev:provenance/results/ddo154_force_grid_1749741/profile.json" > profile.json
git -C "$repo" show "$rev:provenance/results/ddo154_photometric_halo_20261203/summary.json" > halo.json
cp "$maps/../iorio2017/ddo154_onlinetab.txt" iorio.txt
echo "203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853  iorio.txt" | sha256sum -c -
sha256sum profile.json halo.json iorio.txt >> parents.sha256
export MPLCONFIGDIR="$root/mpl" PYTHONOPTIMIZE=0
archive=provenance/results/ddo154_fixed_source_inputs_20261202
for file in hi_profile_code.dat source_contract.json; do
    git -C "$repo" show "$rev:$archive/$file" > "$file"
done
git -C "$repo" show "$rev:$archive/variants/thick_hi/source_contract.json" > thick.json
sha256sum hi_profile_code.dat source_contract.json thick.json >> parents.sha256
git -C "$repo" show "$rev:provenance/results/ddslope_1762673/cases.csv" > previous.csv
cap=provenance/results/ddcap_1763240
git -C "$repo" archive "$rev" "$cap"/{residuals.csv,artifacts.sha256} | tar -xf -
(cd "$cap"; sha256sum -c --ignore-missing artifacts.sha256)
cp "$cap/residuals.csv" .
sha256sum residuals.csv previous.csv >> parents.sha256
control=provenance/results/ddpartial_1763262
git -C "$repo" archive "$rev" "$control"/{cases.csv,artifacts.sha256} | tar -xf -
(cd "$control"; sha256sum -c --ignore-missing artifacts.sha256)
cp "$control/cases.csv" control.csv
sha256sum control.csv >> parents.sha256
git -C "$repo" show "$rev:provenance/results/ddjointmass_1763220/fits.csv" > masses.csv
sha256sum masses.csv >> parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddprecision.py "$maps"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv cases.csv channels.csv > artifacts.sha256
echo DDPRECISION_COMPLETE > COMPLETE
