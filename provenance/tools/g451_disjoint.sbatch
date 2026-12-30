#!/bin/bash
#SBATCH --job-name=rar-g451-disjoint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_disjoint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_disjoint_%j.err
# Only read the two production outputs at redshift 58.832 and the initial grids.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
seed=$base/initial_conditions/g451_seed_pair_1801685
src=$base/analysis/g451_translation_1898949
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_disjoint.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_disjoint_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq 'G451_TRANSLATION_VERIFIED history' "$src/COMPLETE"
grep -Fxq '06c66e9444847a3704c2448b0d41155cee447517' "$src/revision.txt"
(cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
for name in g451_translation lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages ramses_snapshot_units;do
    show "$name.py" >"$name.py"
    cmp "$name.py" "$src/$name.py"
done
show g451_disjoint.py >g451_disjoint.py
cp "$src"/{selection.json,parent_cells.csv.gz,snapshots.txt,selected.sha256} .
(cd "$seed";sha256sum --strict --status -c "$out/selected.sha256")
sha256sum "$src"/{COMPLETE,artifacts.sha256,inputs.sha256,parents.sha256} >parents.sha256
read -r stage l q < <(tail -1 snapshots.txt)
test "$stage" = extend
for f in "$l" "$q";do
    [[ $f == "$base"/runs/g451_extend_*/output_*/data_*.h5 && -f $f && ! -L $f ]]
    dir=$(dirname "$(dirname "$f")")
    (cd "$dir";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    sha256sum "$dir"/{COMPLETE,artifacts.sha256,checkpoint.sha256} >>parents.sha256
done
sha256sum *.py selection.json parent_cells.csv.gz snapshots.txt selected.sha256 revision.txt job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_disjoint.py "$seed"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch snapshots.txt inputs.sha256 parents.sha256 disjoint.csv disjoint.json >artifacts.sha256
echo G451_DISJOINT_VERIFIED >COMPLETE
