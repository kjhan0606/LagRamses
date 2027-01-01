#!/bin/bash
#SBATCH --job-name=rar-g451-amr-mass
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_amr_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_amr_mass_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
py=/home/kjhan/miniconda3/bin/python
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(show tools/g451_amr_mass.sbatch)
out=$base/analysis/g451_amr_mass_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Four original verified G451 fields. No evolution, new snapshots or backups." >policy.txt
for name in g451_amr_mass test_g451_amr_mass g451_refine g451_birth_conditions g451_writer \
            g451_rank_epoch ramses_snapshot_units lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done
reg=results/g451_region_history_1860287
show "$reg/parent_cells.csv.gz" >parent_cells.csv.gz
show "$reg/artifacts.sha256" | grep '  parent_cells.csv.gz$' | sha256sum --strict --status -c -
ref=$base/analysis/g451_fine_region_1923024
(
    cd "$ref"
    test ! -e FAILED
    grep -Fxq G451_FINE_REGION_VERIFIED COMPLETE
    grep -Fxq 6b6dd7432ba9bf02b6ebfda0b488a9440a5cfb37 revision.txt
    grep -q '  fine_region.json$' artifacts.sha256
    sha256sum --strict --status -c artifacts.sha256 parents.sha256
)
sha256sum "$ref/"{COMPLETE,revision.txt,artifacts.sha256,parents.sha256,fine_region.json} >parents.sha256
cp "$ref/fine_region.json" .
cmp "$ref/fine_region.json" fine_region.json
"$py" -sB -m unittest -v test_g451_amr_mass >tests.log 2>&1
check_input(){
    local epoch=$1 model=$2 writer=$3 number=$4 run
    run=$base/runs/g451_${epoch}_${model}_$writer
    (
        cd "$run"
        test ! -e FAILED
        grep -Fxq "G451_${epoch^^}_VERIFIED $model" COMPLETE
        awk -v file="output_$number/data_$number.h5" '$2==file {n++} END {exit n!=1}' checkpoint.sha256
        sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
    )
    sha256sum "$run/"{COMPLETE,artifacts.sha256,checkpoint.sha256,effective.nml,summary.json} >>"$model.sha256"
}
# Check the two restart lineages independently. Wait for both before using either.
check_lineage(){
    check_input step621 "$1" "$2" 00004
    check_input z39 "$1" "$3" 00005
}
check_lineage l 1804836 1913267 &
left=$!
check_lineage q 1804835 1910324 &
right=$!
rc=0
wait "$left" || rc=$?
wait "$right" || rc=$?
(( rc == 0 ))
cat l.sha256 q.sha256 >>parents.sha256
sha256sum job.sbatch revision.txt policy.txt *.py fine_region.json parent_cells.csv.gz parents.sha256 >inputs.sha256
"$py" -sB g451_amr_mass.py "$base/runs" >measurement.log
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parents.sha256 tests.log measurement.log matched.json >artifacts.sha256
echo G451_AMR_MASS_VERIFIED >COMPLETE
