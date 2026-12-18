#!/bin/bash
#SBATCH --job-name=rar-strain
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=5G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_strain.sbatch")
root=$base/analysis/peak_strain_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in peak_strain peak_gas_motion lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
prior=$base/analysis/peak_epoch_sites_1776297
cp "$prior"/{sites.npz,pilot.tsv} .
git -C "$repo" show "$rev:provenance/results/peak_epoch_sites_1776297/inputs.sha256" | grep -E '  (sites.npz|pilot.tsv)$' > catalog.sha256
test "$(wc -l < catalog.sha256)" = 2
sha256sum --strict --status -c catalog.sha256
case "$2" in
    original) branches=(q l);;
    controls) branches=(n);;
    fine) branches=(qfine);;
    *) exit 2;;
esac
declare -A run=([q]=qepoch_minmod_1774530 [l]=lepoch_1775998 [n]=nepoch_minmod_1774584 [qflip]=qepoch_minmod_flip_1776096 [nflip]=nepoch_minmod_flip_1776097 [qfine]=qepoch_minmod_fine_1776009)
for k in "${branches[@]}";do
    ln -s "$base/runs/peak_parent_${run[$k]}" "$k"
    flag=${k:0:1}
    if [[ $k == l ]];then flag=lcdm;fi
    (cd "$k";grep -Fxq "${flag^^}100_EPOCH_VERIFIED" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$k"/{artifacts.sha256,summary.json,output_00001/{info_00001.txt,data_00001.h5}} >> sources.sha256
done
git -C "$repo" show "$rev:provenance/results/peak_gas_support_1776796/summary.json" > q-reference.json
git -C "$repo" show "$rev:provenance/results/peak_gas_support_1776797/summary.json" > l-reference.json
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_strain.py "${branches[@]}" > summary.json
sha256sum job.sbatch revision.txt *.py catalog.sha256 pilot.tsv sites.npz sources.sha256 *-reference.json summary.json *.npy > artifacts.sha256
echo GAS_STRAIN_VERIFIED > COMPLETE
