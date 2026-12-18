#!/bin/bash
#SBATCH --job-name=rar-p2-dense-verify
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dense_verify_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dense_verify_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
old=$base/rar_p2_fit_dense_1778288
new=$base/rar_p2_fit_dense_${2:?parent job id}
out=$base/rar_p2_dense_verify_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_dense_replay_check.sbatch")
for src in "$old" "$new"; do
    (cd "$src"; grep -Fxq DR1_FIT_DENSE_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
done
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/rar_paper2_dense_replay_check.py" > analysis.py
ln -s "$old/group_logs.npz" old_group_logs.npz
ln -s "$new/group_logs.npz" new_group_logs.npz
ln -s "$new/scores.csv" scores.csv
sha256sum job.sbatch revision.txt analysis.py old_group_logs.npz new_group_logs.npz scores.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt analysis.py verification.json > artifacts.sha256
echo DR1_DENSE_REPLAY_VERIFIED > COMPLETE
