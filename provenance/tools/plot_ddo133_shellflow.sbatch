#!/bin/bash
#SBATCH --job-name=rar-d13-splot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo133_shellflow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo133_shellflow_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/plot_ddo133_shellflow.sbatch")
root=$base/plot_ddo133_shellflow_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/plot_ddo133_shellflow.py" > run.py
b=$base/ddo133_shellflow_1754603
(cd "$b";grep -Fxq DDO133_SHELLFLOW_COMPLETE COMPLETE;grep -Fxq d46c5b7393f6fae8f778ea71a74e1b0d68da44f5 revision.txt;sha256sum -c --status artifacts.sha256)
cp "$b"/products/{distances,coeff}.csv .
sha256sum *.csv job.sbatch revision.txt run.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=$root/mpl
/home/kjhan/miniconda3/bin/python -B run.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum analysis.log shell.pdf shell.png ages.csv inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
