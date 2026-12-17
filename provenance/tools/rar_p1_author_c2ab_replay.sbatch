#!/bin/bash
#SBATCH --job-name=rar-p1-author-replay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_author_c2ab_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_author_c2ab_replay_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
stage=/home/kjhan/BackUP/rar/build/paper1_author_c2ab711_20261217
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_author_c2ab_replay.sbatch")
grep -Fxq c2ab711b62199dfff9658027b3b62c33454047e5 "$stage/source/revision.txt"
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/analysis/rar_p1_author_c2ab_replay_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Replays the packaged numerical summaries from compact stored inputs. No new raw cubes, observations, snapshots or backups. Reserve 2 GiB.' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt "$stage/manuscript.pdf" "$stage/source/paper1.tex" "$stage/reproduction/RAR_Paper_I_replay_7b0c6b97.zip" "$stage/new-results/replay.sh" > inputs.sha256
export PYTHON=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
(cd "$stage"; bash new-results/replay.sh "$out/new-results") > new-replay.log 2>&1
unzip -q "$stage/reproduction/RAR_Paper_I_replay_7b0c6b97.zip" -d core-input
(cd core-input; sha256sum --status -c SHA256SUMS)
bash core-input/rebuild.sh "$out/core-results" > core-replay.log 2>&1
grep -Fxq NEW_RESULT_REPLAY_MATCHED new-replay.log
grep -Fq 'Recovered the NGC 7793 fields and halo assignments on four grids.' core-replay.log
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 new-replay.log core-replay.log new-results/*.json > artifacts.sha256
printf '%s\n' RAR_P1_AUTHOR_C2AB_COMPACT_REPLAYS_VERIFIED > COMPLETE
