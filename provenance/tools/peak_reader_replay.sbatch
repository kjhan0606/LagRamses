#!/bin/bash
#SBATCH --job-name=rar-L13-replay
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reader_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reader_replay_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reader_replay.sbatch")
d=$base/runs/lcdm_peak_base_tree_1772772
out=$base/analysis/peak_reader_replay_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$d"/{ic8,ic9,ic10,ic11,ic12,ic13,matched.json,run.log} .
for f in lcdm_g434_metal_layout lcdm_g434_metal_pair lcdm_peak_l13_gate lcdm_g434_trace_density;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
sha256sum *.py matched.json run.log ic*/ic_refmap ic*/ic_pvar_00013 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B lcdm_peak_l13_gate.py audit
cmp summary.json <(git -C "$repo" show "$rev:provenance/results/lcdm_peak_base_tree_1772772/summary.json")
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json revision.txt job.sbatch > artifacts.sha256
echo REPLAY_VERIFIED > COMPLETE
