#!/bin/bash
#SBATCH --job-name=rar-iv-gasview
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_gasview_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_gasview_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/iv_gasview.sbatch")
out=$base/analysis/iv_gasview_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Project eight existing FIRE-2 gas samples. No snapshots, backups or hydrodynamic evolution." >policy.txt
show(){ git -C "$repo" show "$rev:provenance/$1"; }
for t in iv_gasview g451_contrast;do show "tools/$t.py" >"$t.py"; done
for item in iv_check_1894502:kinematics.csv iv_check_1894502:response.csv iv_field_1894441:rings.csv;do
    file=${item#*:}
    show "results/${item%:*}/$file" >"$file"
    show "results/${item%:*}/artifacts.sha256" | awk -v f="$file" '$2==f'|sha256sum --strict --status -c -
done
src=$base/analysis/iv_field_1894441
grep -Fxq IV_FIELD_VERIFIED "$src/COMPLETE"
cmp "$src/artifacts.sha256" <(show results/iv_field_1894441/artifacts.sha256)
(cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 source.sha256)
sha256sum "$src"/{artifacts.sha256,source.sha256} >parents.sha256
cp "$src"/{native,reference,stencil}.py .
ln -s "$src"/m11?.npz .
sha256sum --strict --status -c "$src/source.sha256"
sha256sum job.sbatch *.txt *.py *.csv *.npz parents.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB iv_gasview.py >progress.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 progress.txt summary.csv views.csv >artifacts.sha256
echo IV_GASVIEW_VERIFIED >COMPLETE
