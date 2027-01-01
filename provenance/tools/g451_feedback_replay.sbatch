#!/bin/bash
#SBATCH --job-name=rar-g451-feedback-replay
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_feedback_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_feedback_replay_%j.err
# Two completed writers. No evolution, snapshot copies or downstream submissions.
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
py=/home/kjhan/miniconda3/bin/python
rev=$1
[[ $# == 3 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_feedback_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_feedback_replay_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
printf '%s\n' "$2" "$3" >writers.txt
for name in g451_birth_conditions g451_birth_mass test_g451_birth_mass g451_feedback_replay g451_population g451_live_header peak_qpp_p3_epoch ramses_snapshot_units \
            g451_first_rar_observer g451_l13_history g451_z49_registration test_g451_birth_clock test_g451_feedback_replay; do
    show "provenance/tools/$name.py" >"$name.py"
done
show patch/lagRamses/aux/validate_smbh_capture_ledger.py >validate_smbh_capture_ledger.py
sha256sum job.sbatch revision.txt writers.txt *.py >inputs.sha256
"$py" -sB -m unittest -v test_g451_birth_mass test_g451_feedback_replay test_g451_birth_clock >tests.log 2>&1
"$py" -sB g451_feedback_replay.py "$base" "$2" "$3" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt writers.txt inputs.sha256 tests.log summary.json >artifacts.sha256
echo G451_FEEDBACK_REPLAY_VERIFIED >COMPLETE
