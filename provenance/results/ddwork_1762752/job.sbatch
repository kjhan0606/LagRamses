#!/bin/bash
#SBATCH --job-name=rar-ddwork
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddwork_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddwork_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddwork.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ddwork_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{ddwork,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py provenance/results/ddimit_1762729/{fits.csv,artifacts.sha256} provenance/results/ddo154_fixed_source_inputs_20261202/{hi_profile_code.dat,star_profile_code.dat,source_contract.json} | tar -xf -
(cd provenance/results/ddimit_1762729 && sha256sum -c --ignore-missing artifacts.sha256)
cp provenance/results/ddimit_1762729/fits.csv .
cp provenance/results/ddo154_fixed_source_inputs_20261202/{hi_profile_code.dat,star_profile_code.dat,source_contract.json} .
sha256sum *.dat fits.csv source_contract.json > parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl" PYTHONOPTIMIZE=0
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddwork.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv > artifacts.sha256
echo DDWORK_COMPLETE > COMPLETE
