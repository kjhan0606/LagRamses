#!/bin/bash
#SBATCH --job-name=rar-g451-shearplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_shearplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_shearplot_%j.err
# Read only the compact measurements, including the initial gas in each model.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
shift
[[ $rev =~ ^[a-f0-9]{40}$ && $# -ge 1 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_shearplot.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_shearplot_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch; echo "$rev" >revision.txt
show g451_shearplot.py >g451_shearplot.py
for id in "$@";do
    [[ $id =~ ^[0-9]+$ ]]
    src=$base/analysis/g451_shear_$id
    (cd "$src";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
    mode=$(cat "$src/mode.txt")
    [[ $mode =~ ^(history|step621|z39|control)$ ]]
    grep -Fxq "G451_SHEAR_VERIFIED_$mode" "$src/COMPLETE"
    # The writer IDs changed on recovery. Verify the original job against
    # its own pinned source and require identical estimators across epochs.
    writer=$(cat "$src/revision.txt")
    [[ $writer =~ ^[a-f0-9]{40}$ ]]
    cmp "$src/job.sbatch" <(git -C "$repo" show "$writer:provenance/tools/g451_shear.sbatch")
    for f in g451_shear.py g451_tracer_flow.py;do
        cmp "$src/$f" <(show "$f")
    done
    test ! -e "data_$mode.json"
    sha256sum "$src"/{artifacts.sha256,fits.json,revision.txt} >>parents.sha256
    cp "$src/fits.json" "data_$mode.json"
done
test -s data_history.json
sha256sum job.sbatch revision.txt g451_shearplot.py parents.sha256 data_*.json >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_shearplot.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 angular.csv angular.pdf angular.png >artifacts.sha256
echo G451_SHEARPLOT_VERIFIED >COMPLETE
