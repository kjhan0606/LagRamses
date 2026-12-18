#!/bin/bash
#SBATCH --job-name=rar-disc-force-part
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_force_partition_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_force_partition_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_disc_force_partition.sbatch")
out=$base/analysis/peak_disc_force_partition_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/runs/peak_disc_cdm_1781801" src
(cd src; grep -Fxq RUNS_FINISHED COMPLETE; sha256sum --strict --status -c inputs.sha256 results.sha256 ic.sha256)
git -C "$repo" show "$rev:provenance/tools/peak_disc_force_partition.py" > check.py
echo 'Read existing small HDF5 outputs only. No simulation, snapshots or backups. Budget 32 MiB.' > policy.txt
sha256sum job.sbatch revision.txt check.py policy.txt src/{inputs.sha256,results.sha256,ic.sha256} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB check.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json > artifacts.sha256
echo FORCE_PARTITION_VERIFIED > COMPLETE
