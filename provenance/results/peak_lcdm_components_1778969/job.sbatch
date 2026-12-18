#!/bin/bash
#SBATCH --job-name=rar-lcdm-comp
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_components_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_components_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_lcdm_components_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_lcdm_components.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in peak_lcdm_components peak_gas_window peak_aperture lcdm_g205_spatial_refinement_z49 peak_particle_phase peak_force_kernel ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
id=${2:?fixed-pc analysis id}
[[ $id =~ ^[0-9]+$ ]]
ln -s "$base/analysis/peak_fixed_pc_$id" fixed
(cd fixed;grep -Fxq FIXED_PC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
if [[ $id == 1778776 ]];then
    lo=1778200;hi=1776871;tag=EARLY
    cmp fixed/artifacts.sha256 <(git -C "$repo" show "$1:provenance/results/peak_fixed_pc_1778776/artifacts.sha256")
else
    lo=$3;hi=$4;tag=SEGMENT
    [[ $lo =~ ^[0-9]+$ && $hi =~ ^[0-9]+$ ]]
fi
ln -s "$base/runs/peak_zoom_lepoch_$hi" l14
ln -s "$base/runs/peak_cut13_lcdm_$lo" l13
grep -Fxq "LCDM_ZOOM_${tag}_VERIFIED" l14/COMPLETE
grep -Fxq "CUT13_LCDM_${tag}_VERIFIED" l13/COMPLETE
sha256sum *.py fixed/{inputs.sha256,artifacts.sha256,vectors.npz,summary.json} > inputs.sha256
for d in l13 l14;do
    grep -Eq "^[[:space:]]*ivar_refine=18$" "$d/effective.nml"
    grep -F "  $d/artifacts.sha256" fixed/inputs.sha256 | sha256sum --strict --status -c -
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,summary.json} >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_lcdm_components.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json components.npz > artifacts.sha256
echo LCDM_COMPONENTS_VERIFIED > COMPLETE
