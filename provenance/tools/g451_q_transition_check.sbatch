#!/bin/bash
#SBATCH --job-name=rar-g451-q-transition-check
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=6G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_transition_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_transition_check_%j.err
set -Eeuo pipefail
umask 077
module purge
# This read-only comparison uses isolated Python and the archived HDF5 files.
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=$base/runs/g451_q_transition_Zlm22Usm
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 3 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q_transition_check.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_q_transition_check_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
cat >parents.sha256 <<EOF
7726bdc2bf7f8d05b0ff40855785a93a217443062b986aa5caf5496bc4476b81  $src/inputs.sha256
6318ecf27ffe716d09952ae9c956503197d2fe5970dc7d73a33630a91e334576  $src/snapshots.sha256
0e477ed4ba00e1b5f46a2e1bb187ad9558b9ed168be4f64cc6126e456f78a153  $src/stage.sha256
6fc6dc293fcedb26403940e581075ee894ca1f53e7802b9652b5b0153e4393ae  $src/parents.sha256
EOF
sha256sum --strict --status -c parents.sha256
grep -Fxq 1919507 "$src/claimed/id"
grep -Fxq 151 "$src/FAILED"
(cd "$src"; sha256sum --strict --status -c inputs.sha256 snapshots.sha256 stage.sha256 parents.sha256)
for arm in l13 l12 fallback; do
    mkdir "$arm"
    ln -s "$src/$arm/b" "$arm/b"
done
sha256sum {l13,l12}/b/*/{rank_*.log,runtime.txt} fallback/b/resume/{rank_*.log,runtime.txt} >logs.sha256
while read -r hash data; do
    dir="$src/${data%/*}"
    num=${dir##*_}
    sha256sum "$dir"/{COMPLETE,info_"$num".txt,header_"$num".txt} >>logs.sha256
done <"$src/snapshots.sha256"
cp "$src"/*.py "$src/hilbert.f90" .
show provenance/tools/g451_q_transition.py >g451_q_transition.py
for name in g451_population g451_birth_clock test_g451_birth_clock; do
    show "provenance/tools/$name.py" >"$name.py"
done
show provenance/results/g451_live_epoch_check_1899696/b.json >reference.json
sha256sum job.sbatch revision.txt parents.sha256 logs.sha256 *.py hilbert.f90 reference.json >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_birth_clock >tests.log 2>&1
"$py" -IsB g451_q_transition.py --parallel
"$py" -sB g451_birth_clock.py "$src"
sha256sum --strict --status -c inputs.sha256 logs.sha256 parents.sha256
(cd "$src"; sha256sum --strict --status -c snapshots.sha256)
sha256sum inputs.sha256 logs.sha256 parents.sha256 summary.json clocks.json tests.log */comparison.json */diagnostic.json >artifacts.sha256
echo G451_Q_TRANSITION_MEASURED >COMPLETE
