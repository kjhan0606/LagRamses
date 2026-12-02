#!/bin/bash
#SBATCH --job-name=rar-qumond-efe-reference
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_efe_reference_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_efe_reference_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/qumond_efe_reference_${SLURM_JOB_ID:?}
revision=${1:?Pass the committed full Git revision}
python=/home/kjhan/miniconda3/bin/python3

test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp -s "$0" <(git -C "$repo" show "$revision:provenance/tools/rar_qumond_efe_reference.sbatch")
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cp "$0" "$root/job.sbatch"
git -C "$repo" show "$revision:provenance/results/rar_qumond_efe_reference_20261203/audit.py" > "$root/audit.py"
git -C "$repo" show "$revision:provenance/tools/analyze_qumond_spherical_reference.py" > "$root/analyze_qumond_spherical_reference.py"
cp "$project/data/sparc/MassModels_Lelli2016c.mrt" "$root/"
printf 'revision=%s\nRAMSES_snapshots=0\nnew_IC_fields=0\nsynthetic_grid_sizes=16,32,64\n' "$revision" > "$root/output_policy.txt"
cd "$root"
printf '%s  %s\n' 9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c MassModels_Lelli2016c.mrt |
    sha256sum -c --status
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
srun --mpi=pmi2 env -u LD_LIBRARY_PATH "$python" audit.py MassModels_Lelli2016c.mrt summary.json
sha256sum job.sbatch output_policy.txt audit.py analyze_qumond_spherical_reference.py \
    MassModels_Lelli2016c.mrt summary.json > artifacts.sha256
sha256sum -c artifacts.sha256 --status
printf 'periodic_external_field_reference=complete\nRAMSES_snapshots=0\n' > COMPLETE
