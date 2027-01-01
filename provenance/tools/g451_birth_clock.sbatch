#!/bin/bash
#SBATCH --job-name=rar-g451-birth-clock
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_clock_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=$base/runs/g451_q_transition_Zlm22Usm
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 3 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_birth_clock.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_birth_clock_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_birth_clock g451_population g451_live_header peak_qpp_p3_epoch ramses_snapshot_units test_g451_birth_clock; do
    show "tools/$name.py" >"$name.py"
done
show results/g451_q_transition_1919507/snapshots.sha256 >snapshots.sha256
cmp snapshots.sha256 "$src/snapshots.sha256"
grep -Fxq 1919507 "$src/claimed/id"
(cd "$src"; sha256sum --strict --status -c "$out/snapshots.sha256")
sha256sum "$src"/{l13,l12}/b/{through,cut,resume}/rank_{0..3}.log "$src"/fallback/b/resume/rank_{0..3}.log >parents.sha256
while read -r hash data;do
    dir="$src/${data%/*}"
    num=${dir##*_}
    sha256sum "$dir"/{COMPLETE,info_"$num".txt,header_"$num".txt} >>parents.sha256
done <snapshots.sha256
sha256sum job.sbatch revision.txt *.py snapshots.sha256 parents.sha256 >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_birth_clock >tests.log 2>&1
"$py" -sB g451_birth_clock.py "$src"
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$src"; sha256sum --strict --status -c "$out/snapshots.sha256")
sha256sum inputs.sha256 parents.sha256 tests.log clocks.json >artifacts.sha256
echo G451_BIRTH_CLOCK_VERIFIED >COMPLETE
