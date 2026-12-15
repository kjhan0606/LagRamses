#!/bin/bash
#SBATCH --job-name=rar-shock-slab
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_shock_profile_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_shock_profile_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shock_profile.sbatch")
src=$base/analysis/paired_shock_compare_1761495
out=$base/analysis/paired_shock_profile_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
check(){
    (cd "$src"
     grep -Fxq RAR_SHOCK_REFERENCE_VERIFIED COMPLETE
     grep -Fxq 5515446ca2a8f43bf5be2b5c36c7d8a861a34bff revision.txt
     echo '89b81ed4eb10a80bac50bae762d75e1d5f5dd1fd25b83d136965bcdfa615bead  artifacts.sha256'|sha256sum --status -c
     sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
}
check
echo "$rev" > revision.txt
cp "$0" job.sbatch
mkdir replay
cp "$src"/replay/*.{npz,py} replay/
git -C "$repo" show "$rev:provenance/tools/paired_shock_profile.py" > replay/paired_shock_profile.py
sha256sum "$src"/{artifacts,inputs,parents}.sha256 > parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 replay/* > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs -c 'import numpy,sys,matplotlib;print(sys.version, numpy.__version__, matplotlib.__version__)' > versions.txt
(cd replay
 "$py" -Bs paired_shock_compare.py
 for t in collision shear;do cmp "$t.csv" "$src/replay/$t.csv";done
 "$py" -Bs paired_shock_profile.py
) | tee report.txt
check
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 report.txt versions.txt replay/*.csv replay/gas_shock.{pdf,png} > artifacts.sha256
echo RAR_SHOCK_PROFILE_VERIFIED > COMPLETE
