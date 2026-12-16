#!/bin/bash
#SBATCH --job-name=rar-wave-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_phase_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_phase.sbatch")
src=$base/analysis/paired_stream_fine_1762232
ref=$base/runs/paired_fft128_1760865_9af5bb17
(cd "$src"
 grep -Fxq STREAM_REPLAYED COMPLETE
 grep -Fxq f78b2aeb3116739f38f70a88593090274e438c87 revision.txt
 sha256sum --status -c inputs.sha256 parents.sha256 artifacts.sha256)
(cd "$ref"
 sha256sum --status -c <<'REF'
6156813ae0d25eab2aba68141dc7509970cbf49883ad4f758eeec405be2f9b45  qumond/density.npz
104fd4f0b0010a6d33b79a7247d605108855a67d7e70a31ead4b5ee8e48cfff4  newtonian/density.npz
REF
)
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
out=$base/analysis/paired_stream_phase_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/paired_stream_phase.py" > paired_stream_phase.py
sha256sum "$src"/{inputs,parents,artifacts}.sha256 "$ref"/{newtonian,qumond}/density.npz > parents.sha256
cp "$src"/replay/factorial.csv .
sha256sum paired_stream_phase.py factorial.csv job.sbatch revision.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -IB -c 'import sys,numpy;print(sys.version,numpy.__version__)' > versions.txt
"$py" -IB paired_stream_phase.py export "$ref" "$src/replay" |tee export.txt
"$py" -IB paired_stream_phase.py |tee report.txt
sha256sum --status -c parents.sha256 inputs.sha256
sha256sum inputs.sha256 parents.sha256 versions.txt fields.npz export.txt report.txt phase.csv > artifacts.sha256
echo STREAM_PHASE_VERIFIED > COMPLETE
