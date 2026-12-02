#!/bin/bash
#SBATCH --job-name=rar-ddo154-hi-force
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hi_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hi_force_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
sparc=$project/data/sparc/MassModels_Lelli2016c.mrt
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_hi_force_${SLURM_JOB_ID:?}
revision=${1:?Pass the full committed Git revision}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
mkdir "$out"
trap 'touch "$out/FAILED"' ERR
cp -p "$0" "$out/job.sbatch"
cp -p "$sparc" "$out/MassModels_Lelli2016c.mrt"
git -C "$repo" show "$revision:provenance/tools/ddo154_hi_force.py" > "$out/analysis.py"
git -C "$repo" show "$revision:provenance/results/ddo154_hi_annuli_1595549/annuli.csv" > "$out/annuli.csv"
printf '%s\n' "$revision" > "$out/source_revision.txt"
printf '%s  %s\n' \
    9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c MassModels_Lelli2016c.mrt \
    f1f4fe42322fd5bd0b780d7550f9230f9df0085d7f69fb7f39884c60e784065b annuli.csv > "$out/observations.sha256"
(cd "$out" && sha256sum -c observations.sha256 --status)

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 "$out/analysis.py" \
    "$out/annuli.csv" "$out/MassModels_Lelli2016c.mrt" "$out/results"
(cd "$out" && sha256sum job.sbatch analysis.py source_revision.txt observations.sha256 \
    results/gas_force.csv results/summary.json > artifacts.sha256 && sha256sum -c artifacts.sha256 --status)
printf 'DDO154_HI_NEWTONIAN_FORCE_COMPARISON_COMPLETE\n' > "$out/COMPLETE"
