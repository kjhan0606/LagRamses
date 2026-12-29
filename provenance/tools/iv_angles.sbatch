#!/bin/bash
#SBATCH --job-name=rar-iv-angles
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_angles_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_angles_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/iv_angles.sbatch")
[[ $2 =~ ^[0-9]+$ ]]
src=$base/analysis/iv_harmonics_$2
grep -Fxq IV_HARMONICS_VERIFIED "$src/COMPLETE"
(cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$src/job.sbatch" <(show tools/iv_harmonics.sbatch)
cmp "$src/iv_harmonics.py" <(show tools/iv_harmonics.py)
out=$base/analysis/iv_angles_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read existing in-plane forces from $src. No dynamics, snapshots or backups." >policy.txt
sha256sum "$src/artifacts.sha256" >parents.sha256
ln -s "$src"/{harmonics.csv,summary.json} .
show tools/iv_angles.py >iv_angles.py
sha256sum job.sbatch *.txt *.py summary.json harmonics.csv parents.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -sB iv_angles.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 response.csv response.json angles.pdf angles.png >artifacts.sha256
echo IV_ANGLES_VERIFIED >COMPLETE
