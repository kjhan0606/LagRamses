#!/bin/bash
#SBATCH --job-name=rar-g451-fine-region
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_fine_region_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_fine_region_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_fine_region.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_fine_region_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
printf '%s\n' 'Read two verified G451 output_00005 checkpoints. Zero new snapshots and backups.' >policy.txt
for name in g451_fine_region test_g451_fine_region g451_rank_epoch g451_writer \
            g451_region_history ramses_snapshot_units zoom_inner_spin zoom_paired_ages \
            lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done
origin=g451_region_history_1860287
for name in origins.csv.gz history.csv membership.csv; do
    cp "$base/analysis/$origin/$name" .
    show "results/$origin/artifacts.sha256" | awk -v name="$name" '$2 == name' |
        sha256sum --strict --status -c -
done
l=$base/runs/g451_z39_l_1913267
q=$base/runs/g451_z39_q_1910324
verify_parent(){
    local model=$1 run=$2
    (
        cd "$run"
        test ! -e FAILED
        grep -Fxq "G451_Z39_VERIFIED $model" COMPLETE
        awk '$2=="output_00005/data_00005.h5" {n++} END {exit n!=1}' checkpoint.sha256
        sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
    )
    sha256sum "$run/"{COMPLETE,artifacts.sha256,checkpoint.sha256,summary.json,effective.nml} >"$model.sha256"
}
# One process per snapshot. Complete both checks before opening either field.
verify_parent l "$l" &
pid_l=$!
verify_parent q "$q" &
pid_q=$!
status=0
wait "$pid_l" || status=$?
wait "$pid_q" || status=$?
(( status == 0 ))
cat l.sha256 q.sha256 >parents.sha256
sha256sum job.sbatch revision.txt policy.txt parents.sha256 *.py origins.csv.gz history.csv membership.csv >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_g451_fine_region.py -v >tests.log 2>&1
"$py" -sB g451_fine_region.py "$l" "$q"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt parents.sha256 inputs.sha256 tests.log fine_region.json >artifacts.sha256
printf '%s\n' G451_FINE_REGION_VERIFIED >COMPLETE
