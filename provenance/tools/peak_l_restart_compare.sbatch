#!/bin/bash
#SBATCH --job-name=rar-qpp-l-diff
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=00:50:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_restart_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_restart_compare_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_l_restart_compare.sbatch")
root=$base/analysis/peak_l_restart_compare_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_l_restart_compare peak_common_increment peak_zoom_curl lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
done
echo 'Read-only comparison of ΛCDM zoom data. No new dumps or backups.' >policy.txt
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_l_restart_compare.py test >control.txt
run=$base/runs/peak_qpp_restart_1791636
(cd "$run"
 grep -Fxq QPP_LCDM_RESTART_EVOLVED COMPLETE
 grep -Fxq 55093c18850f5da2aaeb89ee47d98d099158140e revision.txt
 sha256sum --strict --status -c artifacts.sha256 full.sha256)
sha256sum *.py job.sbatch revision.txt policy.txt "$run"/{artifacts.sha256,full.sha256} >inputs.sha256
"$py" -sB peak_l_restart_compare.py "$run"/continuous/output_00002/data_00002.h5 \
    "$run"/{continuous,split}/output_00003/data_00003.h5 >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 control.txt summary.json >artifacts.sha256
echo LCDM_RESTART_FIELDS_MEASURED >COMPLETE
