#!/bin/bash
#SBATCH --job-name=rar-core-time
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_core_time_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_core_time_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_core_time.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
out=$base/analysis/rar_core_time_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Existing ring tables only. No simulations, snapshots, backups, or new velocities." > policy.txt
src=$base/analysis/rar_halo_core_1759927
(cd "$src"; grep -Fxq CORE_CHECKED COMPLETE
 echo '24f53c11a280d70ed50864c1e841604fe0f4a1dd72948ea897c791a0b974fc1c  artifacts.sha256'|sha256sum -c --status
 sha256sum -c --status artifacts.sha256 inputs.sha256)
cp "$src"/{rings.json,distances.json,photometry.txt,rar_halo_core.py,cases.csv} .
git -C "$repo" show "$rev:provenance/tools/rar_core_time.py" > rar_core_time.py
sha256sum revision.txt job.sbatch policy.txt photometry.txt rings.json distances.json rar*.py cases.csv > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs rar_core_time.py > summary.txt
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 summary.txt durations.csv intervals.csv > artifacts.sha256
echo CORE_TIME_CHECKED > COMPLETE
