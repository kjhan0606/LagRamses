#!/bin/bash
#SBATCH --job-name=rar-epot-state
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_energy_state_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_energy_state_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_energy_state.sbatch")
root=$base/analysis/peak_energy_state_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_energy_state.py" >compare.py
for id in 1791636 1791696;do
    d=$base/runs/peak_qpp_restart_$id
    (cd "$d"
     cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qpp_restart_$id/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256
     grep '  split/output_00003/data_00003.h5$' full.sha256 | sha256sum --strict --status -c -)
    sha256sum "$d"/{artifacts.sha256,full.sha256} >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -IsB compare.py "$base"/runs/peak_qpp_restart_{1791636,1791696}/split/output_00003/data_00003.h5 >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch compare.py revision.txt inputs.sha256 summary.json >artifacts.sha256
echo REPAIRED_RESTART_STATE_MEASURED >COMPLETE
