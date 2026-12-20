#!/bin/bash
#SBATCH --job-name=rar-g434-blocks
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_blocks_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_blocks_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/g434_blocks_$SLURM_JOB_ID
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_blocks.sbatch)
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo 'Read only the 512-window tables. Zero snapshots or backups.' >policy.txt
show tools/g434_blocks.py >audit.py
prior=results/g434_response_1793004
show "$prior/COMPLETE" | grep -Fxq G434_COMPRESSION_RESPONSE_VERIFIED
show "$prior/artifacts.sha256" | grep -E '  windows_(128|256).tsv$' > inputs.sha256
test "$(wc -l < inputs.sha256)" = 2
for n in 128 256;do show "$prior/windows_$n.tsv" >"windows_$n.tsv";done
sha256sum job.sbatch audit.py revision.txt policy.txt >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB audit.py >report.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt report.json pred_*.tsv >artifacts.sha256
echo G434_BLOCKS_VERIFIED >COMPLETE
