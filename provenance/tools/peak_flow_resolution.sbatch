#!/bin/bash
#SBATCH --job-name=rar-flow-dt
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flow_resolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flow_resolution_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_flow_resolution.sbatch")
out=$base/analysis/peak_flow_resolution_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_flow_resolution peak_fixed_sites peak_limit_thermal ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
case "$2" in
measure)
    ln -s "$base/runs/peak_parent_lepoch_1780374" lcdm
    ln -s "$base/runs/peak_parent_lepoch_1780511" fine
    ln -s "$base/analysis/peak_limit_thermal_1780524" thermal
    grep -Fxq LIMIT_THERMAL_MEASURED thermal/COMPLETE
    (
        cd thermal;sha256sum --strict --status -c sources.sha256
    )
    dirs=(lcdm fine thermal)
    ;;
compare)
    [[ "$3" =~ ^[0-9]+$ ]]
    ln -s "$base/analysis/peak_flow_resolution_$3" resolution
    ln -s "$base/analysis/peak_fixed_sites_1780495" pair
    grep -Fxq FIXED_SITES_MEASURED pair/COMPLETE
    grep -Fxq FLOW_measure_COMPLETE resolution/COMPLETE
    cmp revision.txt resolution/revision.txt
    dirs=(resolution pair)
    ;;
*) exit 2;;
esac
for d in "${dirs[@]}";do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,COMPLETE} >> sources.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_flow_resolution.py "$2" > measured.json
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 measured.json > artifacts.sha256
echo "FLOW_${2}_COMPLETE" > COMPLETE
