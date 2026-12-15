#!/bin/bash
#SBATCH --job-name=rar-d13-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo133_transient_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo133_transient_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/plot_ddo133_transient.sbatch")
root=$base/plot_ddo133_transient_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/plot_ddo133_transient.py" > run.py
[[ $2 =~ ^[0-9]+$ ]]
src=$base/ddo133_standard120_$2
(cd "$src";grep -Fxq DDO133_STANDARD120_COMPLETE COMPLETE;grep -Fxq 6222a92503fbb88099d5fec7a4a909d1105d8c93 revision.txt;sha256sum -c --status artifacts.sha256)
cp "$src"/products/{sensitivity,audit}.csv .
sha256sum audit.csv sensitivity.csv job.sbatch revision.txt run.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=$root/mpl
/home/kjhan/miniconda3/bin/python -B run.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum analysis.log transient.pdf transient.png inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
