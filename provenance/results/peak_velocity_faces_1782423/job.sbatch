#!/bin/bash
#SBATCH --job-name=rar-vel-faces
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_velocity_faces_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_velocity_faces_%j.err
set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_velocity_faces.sbatch")
case "$2" in
    pilot) mesh=1776625;marker=DUAL_SERIES_VERIFIED ;;
    calibrated) mesh=1782177;marker=REFERENCE_SERIES_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_velocity_faces_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
ln -s "$base/analysis/peak_velocity_swap_1782392" raw
ln -s "$base/analysis/astra_velocity_prepare_1782422" matched
ln -s "$base/runs/peak_dual_series_$mesh" source
grep -Fxq VELOCITY_SWAP_VERIFIED raw/COMPLETE
grep -Fxq MATCHED_VELOCITY_SWAP_READY matched/COMPLETE
grep -Fxq "$marker" source/COMPLETE
for d in raw matched;do (cd "$d";sha256sum --status --strict -c artifacts.sha256 fields.sha256);done
(cd source;sha256sum --status --strict -c artifacts.sha256 full.sha256)
ln -s source/output_00001/data_00001.h5 mesh.h5
for p in peak_velocity_faces astra_velocity_swap lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
sha256sum *.py {raw,matched}/{artifacts,fields}.sha256 source/full.sha256 matched/swap.json > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB peak_velocity_faces.py > summary.json
sha256sum --status --strict -c inputs.sha256
sha256sum revision.txt mode.txt job.sbatch inputs.sha256 summary.json > artifacts.sha256
echo "VELOCITY_FACES_VERIFIED $2" > COMPLETE
