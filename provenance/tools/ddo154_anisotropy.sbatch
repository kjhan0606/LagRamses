#!/bin/bash
#SBATCH --job-name=rar-ddo154-aniso
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_aniso_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_aniso_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/analysis/ddo154_fit_1751317
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo154_anisotropy.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/ddo154_aniso_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read DDO 154 archived columns and kinematics only. No field solve, snapshots, or backups.' "free_bytes=$free" > output_policy.txt
(
    cd "$parent"
    test "$(cat COMPLETE)" = DDO154_SPHERE_REPLAY_COMPLETE
    printf '%s\n' '467471717f251a6ad95c6c74b5485f814777fbe5b5d2b76c7434ae1e790ac864  inputs.sha256' \
       '567ec51744186109f4330b18d38c1a8d95edfdb0fbc85764a7cf909ede020c31  observed_sphere.json' | sha256sum -c -
    sha256sum -c --status inputs.sha256
    sha256sum -c --status results.sha256
)
mkdir inputs
cp "$parent"/inputs/{iorio.txt,hi_profile_code.dat,vertical.json} inputs/
cp "$parent"/observed_sphere.json inputs/
for name in ddo154_reference_grid ddo154_vertical analyze_qumond_spherical_reference ngc2403_external_halo ngc2403_cpu512_radial_holdout ngc2403_fr02_periodic_boxes ngc2403_radial_contrast ddo154_column ddo154_balance ddo154_observed_sphere; do
    cp "$parent/$name.py" .
done
git -C "$repo" show "$rev:provenance/tools/ddo154_anisotropy.py" > ddo154_anisotropy.py
cp "$0" job.sbatch
sha256sum inputs/* *.py job.sbatch revision.txt output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
/home/kjhan/miniconda3/bin/python -Bu ddo154_anisotropy.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum profiles.json bounds.csv envelopes.csv analysis.log > results.sha256
sha256sum -c --status results.sha256
printf 'DDO154_ANISOTROPY_COMPLETE\n' > COMPLETE
