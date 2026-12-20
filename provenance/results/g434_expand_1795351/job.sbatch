#!/bin/bash
#SBATCH --job-name=rar-g434-expand
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_expand_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_expand_%j.err
set -Eeuo pipefail
umask 077
module purge
ulimit -s unlimited
ulimit -c 0
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_expand.sbatch)
out=$base/analysis/g434_expand_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Test an exact expanding flow with the checkpoint velocity gradients. No evolution or dumps. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
src=$base/analysis/g434_advect_1795317
cmp "$src/artifacts.sha256" <(show results/g434_advect_1795317/artifacts.sha256)
(cd "$src";grep -Fxq G434_PASSIVE_STEP_276_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
ln -s "$src/driver" driver
show results/g434_local_1794924/faces.csv >faces.csv
show results/g434_thermal_1794952/cell.csv >cell.csv
show results/g434_recheck_1794919/sources.sha256 >sources.sha256
sha256sum --strict --status -c sources.sha256
grep '^G434_QWORK_V1 276 12 2 ' "$base/runs/g434_qwork_CnHthPSQ/rank_1.log" >site.txt
show tools/g434_qwork.py >g434_qwork.py
show tools/g434_expand.py >g434_expand.py
sha256sum *.py *.csv site.txt driver "$src/artifacts.sha256" >inputs.sha256
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_STACKSIZE=128M
unset RAR_SLOPE_COUNTS
/home/kjhan/miniconda3/bin/python -IsB g434_expand.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 site.txt g434_expand.py expansion.csv gradients.csv >artifacts.sha256
echo G434_EXACT_LOCAL_EXPANSION_ONLY >COMPLETE
