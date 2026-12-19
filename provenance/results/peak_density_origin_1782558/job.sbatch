#!/bin/bash
#SBATCH --job-name=rar-density-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_origin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_origin_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_density_origin.sbatch")
out=$base/analysis/peak_density_origin_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_reference_zoom_1781057" zoom
ln -s "$base/runs/peak_dual_series_1782177" q
ln -s "$base/runs/peak_ledger_run_1781289" l
for name in peak_density_origin peak_seed_force_audit qumond_parent_spectra lcdm_g434_music_replay;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
extract(){ git -C "$repo" show "$rev:provenance/results/$1"; }
extract peak_ic_overlap_1782509/summary.json >overlap.json
extract peak_reference_zoom_1781057/summary.json >target.json
extract peak_reference_zoom_1781057/inputs.sha256 | grep -E '  (parent/wnoise_0008.bin|[ql]/(transfer_z99.dat|work/music.conf))$' | sed 's|  |  zoom/|' >inputs.sha256
for m in q l;do extract peak_ic_overlap_1782509/$m.sha256 | grep '/ic14/ic_deltab$' >>inputs.sha256;done
test "$(wc -l <inputs.sha256)" -eq 7
sha256sum --strict --status -c inputs.sha256
ln -s "$base/analysis/qumond_z99_initial_1758428" prior
for case in coarse_fixed fine fine_tighter;do
    (cd prior;sha256sum --strict --status -c "$case.sha256")
    grep -E '/(samples.npz|settings.json)$' "prior/$case.sha256" | sed 's|  |  prior/|' >>inputs.sha256
    cp "prior/$case/settings.json" "$case.json"
done
test "$(wc -l <inputs.sha256)" -eq 13
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_density_origin.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 job.sbatch revision.txt coarse_fixed.json fine.json fine_tighter.json target.json overlap.json summary.json >artifacts.sha256
echo DENSITY_ORIGIN_VERIFIED >COMPLETE
