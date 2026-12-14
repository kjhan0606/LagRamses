#!/bin/bash
#SBATCH --job-name=rar-ngc1744-grid
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_centre_grids_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_centre_grids_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
revision=${1:?full revision}
parent=$base/ngc1744_centres_${2:?centre job ID}
gas=$base/ngc1744_disc_${3:?gas job ID}
[[ $2 =~ ^[0-9]+$ && $3 =~ ^[0-9]+$ ]]
[[ $# == 3 ]]
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc1744_centre_grids.sbatch")
grep -Fxq NGC1744_CENTRES_COMPLETE "$parent/COMPLETE"
grep -Fxq "$revision" "$parent/revision.txt"
grep -Fxq NGC1744_HI_DISC_COMPLETE "$gas/COMPLETE"
for source in "$parent" "$gas"; do
    test ! -e "$source/FAILED"
    (cd "$source" && sha256sum -c artifacts.sha256)
done
root=$base/ngc1744_centre_grids_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
sha256sum "$parent/artifacts.sha256" "$gas/artifacts.sha256" > parents.sha256
beam=provenance/results/ngc1744_hi_1737671/measured/summary.json
git -C "$repo" archive "$revision" provenance/tools "$beam" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ngc1744_centre_grids.py "$parent/products" "$gas/measured" products
sha256sum revision.txt parents.sha256 "$beam" products/{ray_terms,ray_matching,beam_changes,bends_dex,opposite_m_s2}.csv \
    products/{fine,wide}/{ray_terms,ray_matching,beam_cases,beam_changes,budgets,bends_dex,opposite_m_s2}.csv \
    products/{fine,wide}/{A,B,C,D}/source/{sources.json,{resolved,circular}_disc_map_code.dat.gz} \
    products/{fine,wide}/{A,B,C,D}/fields/{planes.npz,fields.npz,report.json,odd.csv,harmonics.csv,rar.csv} > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC1744_CENTRE_GRIDS_COMPLETE\n' > COMPLETE
