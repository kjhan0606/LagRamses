#!/bin/bash
#SBATCH --job-name=rar-ic-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ic_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ic_overlap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ic_overlap.sbatch")
out=$base/analysis/peak_ic_overlap_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
ln -s "$base/runs/peak_dual_series_1782177" q
ln -s "$base/runs/peak_ledger_run_1781289" l
for d in q l; do
    manifest=inputs.sha256
    if [[ $d == l ]]; then manifest=calibrated.sha256; fi
    grep -E '  ic1[34]/ic_(deltab|velb[xyz]|refmap)$' "$d/$manifest" | sed "s|  ic|  $d/ic|" > "$d.sha256"
    test "$(wc -l < "$d.sha256")" -eq 10
    sha256sum --strict --status -c "$d.sha256"
done
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_ic_overlap qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_ic_overlap.py >summary.json
sha256sum --strict --status -c q.sha256 l.sha256
sha256sum *.py q.sha256 l.sha256 job.sbatch revision.txt summary.json >artifacts.sha256
echo IC_OVERLAP_VERIFIED >COMPLETE
