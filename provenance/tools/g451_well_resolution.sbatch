#!/bin/bash
#SBATCH --job-name=rar-g451-wells-epoch
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_wells_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_wells_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 phase=$2
[[ $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_well_resolution.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 128*1024*1024 ))
out=$base/analysis/g451_wells_${phase}_$SLURM_JOB_ID
prior=()
case "$phase" in
    epoch)
        [[ $# == 2 ]]
        source=$base/analysis/g451_ic_resolution_compare_1915730
        mode=compare
        cmp "$source/revision.txt" <(show results/g451_resolution_continuation_1915730_1915742/analysis_revision.txt)
        ;;
    z71)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ ]]
        source=$base/analysis/g451_ic_resolution_compare-z71_$3
        mode=compare-z71
        prior=("$base/analysis/g451_wells_epoch_$4")
        ;;
    *) exit 2 ;;
esac
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Use four verified G451 snapshots at $phase. No new snapshots or backups. Free bytes $free." >policy.txt
for name in g451_gas_wells g451_well_history g451_well_resolution test_g451_gas_wells test_g451_well_resolution lcdm_g205_spatial_refinement_z49 ramses_snapshot_units zoom_paired_ages g451_l13_history; do
    show "tools/$name.py" >"$name.py"
done
show g451_gas_wells.md >selection.md
show results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
show results/g451_region_history_1860287/artifacts.sha256 | awk '$2=="parent_cells.csv.gz"' | sha256sum --strict --status -c -
(cd "$source"
 test ! -e FAILED
 grep -Fxq "G451_IC_RESOLUTION_VERIFIED $mode" COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 cmp parent_cells.csv.gz "$out/parent_cells.csv.gz")
sha256sum "$source"/{COMPLETE,revision.txt,comparison.json,artifacts.sha256} >parents.sha256
if [[ $phase == z71 ]]; then
    (cd "${prior[0]}"
     test ! -e FAILED
     grep -Fxq 'G451_WELLS_VERIFIED epoch' COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256
     for f in *.py selection.md parent_cells.csv.gz; do cmp "$f" "$out/$f"; done)
    sha256sum "${prior[0]}"/{COMPLETE,artifacts.sha256,wells.json} >>parents.sha256
fi
"$py" -sB -m unittest -v test_g451_gas_wells test_g451_well_resolution >tests.log 2>&1
sha256sum job.sbatch revision.txt *.py selection.md policy.txt tests.log parent_cells.csv.gz parents.sha256 >inputs.sha256
srun --ntasks=1 --cpus-per-task=2 "$py" -sB g451_well_resolution.py "$base" "$source" "$phase" "${prior[@]}"
products=()
if [[ $phase == z71 ]]; then
    show tools/g451_well_evolution.py >g451_well_evolution.py
    "$py" -sB g451_well_evolution.py "${prior[0]}/wells.json" wells.json >energy.json
    products+=(g451_well_evolution.py energy.json)
fi
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 revision.txt policy.txt tests.log wells.json "${products[@]}" >artifacts.sha256
echo "G451_WELLS_VERIFIED $phase" >COMPLETE
