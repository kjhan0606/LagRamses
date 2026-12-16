#!/bin/bash
#SBATCH --job-name=rar-ttide3351
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ttide3351_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ttide3351_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ttide3351.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/ttide3351_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{lcdm_z0_candidate_lagrangian_trace,vla_angst_metadata,ttide3351,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py | tar -xf -
sha256sum provenance/tools/*.py > parents.sha256
ledger=$p/lcdm_photometric_zoom_1578501/parent_inputs.sha256
git -C "$repo" show "$rev:$ledger" | sed -n '1p;5p;6p' >> parents.sha256
sha256sum -c --status parents.sha256
for id in 1764227; do
    d=$p/tfield3351_$id
    git -C "$repo" archive "$rev" "$d"/{artifacts.sha256,rings.csv,sources.csv} | tar -xf -
    (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,rings.csv,sources.csv} >> parents.sha256
done
for pair in tparent3351_1764368:counts tshot3351_1764374:noise; do
    d=$p/${pair%:*}
    file=${pair#*:}.csv
    git -C "$repo" archive "$rev" "$d"/{artifacts.sha256,"$file"} | tar -xf -
    (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,"$file"} >> parents.sha256
done
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/ttide3351.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 tides.csv summary.csv > artifacts.sha256
echo TTIDE3351_COMPLETE > COMPLETE
