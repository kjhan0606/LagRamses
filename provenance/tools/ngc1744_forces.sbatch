#!/bin/bash
#SBATCH --job-name=rar-ngc1744-force
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_forces_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_forces_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
revision=${1:?full revision}
parent=$base/ngc1744_source_${2:?source job ID}
[[ $2 =~ ^[0-9]+$ ]]
shift 2
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc1744_forces.sbatch")
grep -Fxq NGC1744_DISC_SOURCE_COMPLETE "$parent/COMPLETE"
test ! -e "$parent/FAILED"
(cd "$parent" && sha256sum -c artifacts.sha256)
root=$base/ngc1744_forces_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
sha256sum "$parent/artifacts.sha256" > parent.sha256
git -C "$repo" archive "$revision" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ngc1744_forces.py "$parent/products" products "$@"
sha256sum revision.txt parent.sha256 products/{planes.npz,odd.csv,rar.csv,fields.npz,harmonics.csv,report.json} > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC1744_REFERENCE_FORCES_COMPLETE\n' > COMPLETE
