#!/bin/bash
#SBATCH --job-name=rar-gas-match
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_initial_gas_match_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_initial_gas_match_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_initial_gas_match_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_initial_gas_match.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_dual_series_1776625" q
ln -s "$base/runs/peak_zoom_lepoch_1776871" l
for p in peak_initial_gas_match qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" show "$1:provenance/results/peak_gravity_pair_1776909/paired.tsv" > paired.tsv
for d in q l;do
    (cd "$d";grep '  ic14/ic_deltab$' inputs.sha256 | sha256sum --strict --status -c -
    manifest=artifacts.sha256; if [[ $d == q ]];then manifest=full.sha256;fi
    grep "  output_00001/info_00001.txt$" "$manifest" | sha256sum --strict --status -c -)
done
sha256sum *.py target.json paired.tsv {q,l}/{ic14/ic_deltab,output_00001/info_00001.txt} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_initial_gas_match.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json contrast.tsv > artifacts.sha256
echo GAS_CONTRAST_COMPARED > COMPLETE
