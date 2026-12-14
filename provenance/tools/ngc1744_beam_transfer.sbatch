#!/bin/bash
#SBATCH --job-name=rar-ngc1744-transfer
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_transfer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?full revision}
[[ ${2:?disc ID} =~ ^[0-9]+$ && ${3:?source ID} =~ ^[0-9]+$ && ${4:?field ID} =~ ^[0-9]+$ ]]
disc=$base/analysis/ngc1744_disc_$2
source=$base/analysis/ngc1744_source_$3
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc1744_beam_transfer.sbatch")
case ${5:?reference or compiled} in
    reference)
        field=$base/analysis/ngc1744_forces_$4
        manifest=artifacts.sha256
        grep -Fxq NGC1744_REFERENCE_FORCES_COMPLETE "$field/COMPLETE" ;;
    compiled)
        field=$base/runs/ngc1744_fixed_field_$4
        manifest=results.sha256
        grep -Fxq NGC1744_COMPILED_FORCE_CHECKS_COMPLETE "$field/COMPLETE" ;;
    *) exit 2 ;;
esac
grep -Fxq NGC1744_HI_DISC_COMPLETE "$disc/COMPLETE"
grep -Fxq NGC1744_DISC_SOURCE_COMPLETE "$source/COMPLETE"
for parent in "$disc" "$source"; do
    test ! -e "$parent/FAILED"
    (cd "$parent" && sha256sum -c artifacts.sha256)
done
test ! -e "$field/FAILED"
for file in products/planes.npz products/report.json; do
    (cd "$field" && awk -v path="$file" '$2==path' "$manifest" | sha256sum -c -)
done
root=$base/analysis/ngc1744_transfer_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
sha256sum "$disc/artifacts.sha256" "$source/artifacts.sha256" "$field/$manifest" > parents.sha256
beam=provenance/results/ngc1744_hi_1737671/measured/summary.json
git -C "$repo" archive "$revision" provenance/tools "$beam" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ngc1744_beam_transfer.py "$field/products" "$disc/measured/r00_t00.npz" \
    "$source/products/sources.json" transfer.csv "${@:6}"
sha256sum revision.txt parents.sha256 "$beam" transfer.csv transfer.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC1744_BEAM_TRANSFER_COMPLETE\n' > COMPLETE
