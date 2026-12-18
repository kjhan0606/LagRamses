#!/bin/bash
#SBATCH --job-name=rar-seed-inflow
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_inflow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_inflow_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_seed_inflow.sbatch")
out=$base/analysis/peak_seed_inflow_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_qfixed_target_1780480" qumond
ln -s "$base/runs/peak_parent_lepoch_1780511" lcdm
ln -s "$base/analysis/peak_flow_resolution_1780660" resolution
for d in qumond lcdm;do
    (cd "$d";grep -E '  ic8/ic_velb[xyz]$' inputs.sha256|sha256sum --strict --status -c -)
    sha256sum "$d"/ic8/ic_velb? >> sources.sha256
done
if [[ $2 == matched ]];then
    ln -s "$base/analysis/peak_fixed_control_1780613" control
    ln -s "$base/analysis/peak_flow_three_1781223" three
    grep -Fxq FIXED_CONTROL_MEASURED control/COMPLETE
    grep -Fxq FLOW_THREE_MEASURED three/COMPLETE
fi
for d in resolution control three;do
    if test -d "$d";then
        (cd "$d";sha256sum --strict --status -c artifacts.sha256)
        sha256sum "$d"/artifacts.sha256 >> sources.sha256
    fi
done
for name in peak_seed_inflow peak_fixed_sites peak_limit_thermal ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_seed_inflow.py "$2" > inflow.json
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 inflow.json > artifacts.sha256
echo "SEED_INFLOW_VERIFIED $2" > COMPLETE
