#!/bin/bash
#SBATCH --job-name=rar-ngc1744-source
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_source_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_source_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
revision=${1:?full revision}
light=$base/ngc1744_light_${2:?light job ID}
gas=$base/ngc1744_disc_${3:?gas job ID}
[[ $2 =~ ^[0-9]+$ && $3 =~ ^[0-9]+$ ]]
shift 3
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc1744_source.sbatch")
grep -Fxq NGC1744_STELLAR_PHOTOMETRY_COMPLETE "$light/COMPLETE"
grep -Fxq NGC1744_HI_DISC_COMPLETE "$gas/COMPLETE"
for source in "$light" "$gas"; do
    test ! -e "$source/FAILED"
    (cd "$source" && sha256sum -c artifacts.sha256)
done
root=$base/ngc1744_source_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
sha256sum "$light/artifacts.sha256" "$gas/artifacts.sha256" > parents.sha256
git -C "$repo" archive "$revision" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ngc1744_source.py "$light/measured" "$gas/measured" products "$@"
sha256sum revision.txt parents.sha256 products/{sources.json,{resolved,circular}_disc_map_code.dat.gz} > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC1744_DISC_SOURCE_COMPLETE\n' > COMPLETE
