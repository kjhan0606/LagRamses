#!/bin/bash
#SBATCH --job-name=rar-g451-live-report
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_epoch_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_epoch_check_%j.err
# Compare the trajectories read-only. No MPI solver or additional dumps.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
root=$2
job=$3
digest=$4
pair=$5
pair_job=$6
pair_digest=$7
[[ $pair_job =~ ^[0-9]+$ && $pair_digest =~ ^[0-9a-f]{64}$ ]]
[[ $pair == "$base"/runs/g451_live_epoch_???????? && $pair != "$root" ]]
[[ $rev =~ ^[0-9a-f]{40}$ && $digest =~ ^[0-9a-f]{64}$ && $job =~ ^[0-9]+$ ]]
[[ $root == "$base"/runs/g451_live_epoch_???????? ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_live_epoch_check.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_live_epoch_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$digest  $root/artifacts.sha256" >parents.sha256
echo "$pair_digest  $pair/artifacts.sha256" >>parents.sha256
sha256sum --strict --status -c parents.sha256
grep -Fxq "$job" "$root/claimed/jobid"
grep -Fxq "$pair_job" "$pair/claimed/jobid"
grep -Fxq l_pair "$pair/suite.txt"
cmp "$root/l.bin" "$pair/l.bin"
for run in "$root" "$pair";do
(
 cd "$run"
 test "$PWD" = "$(pwd -P)"
 grep -Fxq G451_LIVE_EPOCH_SNAPSHOTS_ONLY COMPLETE
 test ! -e FAILED
 sha256sum --strict --status -c artifacts.sha256 raw.sha256 logs.sha256 inputs.sha256 parents.sha256
)
done
sha256sum "$root"/l/resume/sink_tree_audit_rank*.txt >legacy_tree.sha256
for item in g451_live_epoch_check g451_live_header g451_live_audit g451_qbh_pair g451_stellar_ranks \
        g451_repack g451_hilbert zoom_resume g434_sink_tree_summary;do
    show "$item.py" >"$item.py"
done
git -C "$repo" show "$rev:patch/cuRamses/hilbert.f90" >hilbert.f90
for test in check_grafic_zoom_reader check_qumond_cosmo_step;do
    git -C "$repo" show "$rev:tests/$test.py" >"$test.py"
done
sha256sum job.sbatch revision.txt parents.sha256 legacy_tree.sha256 *.py hilbert.f90 >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB g451_live_epoch_check.py "$root" "$pair"
sha256sum --strict --status -c inputs.sha256 parents.sha256 legacy_tree.sha256
for run in "$root" "$pair";do
 (cd "$run";sha256sum --strict --status -c raw.sha256 logs.sha256)
done
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 legacy_tree.sha256 *.py hilbert.f90 l.json q.json b.json summary.json >artifacts.sha256
echo G451_LIVE_EPOCH_MEASURED >COMPLETE
