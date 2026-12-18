#!/bin/bash
#SBATCH --job-name=rar-cross-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cross_gas_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cross_gas_ic_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_cross_gas_ic_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cross_gas_ic.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_dual_series_1776625" q
ln -s "$base/runs/peak_zoom_lepoch_1776871" l
ln -s l lcdm
grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l/COMPLETE
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 17179869184
echo "Only L8 through L14 gas ICs. No simulations, dumps or backups. Budget 12 GiB, free bytes $free." > output_policy.txt
for name in peak_cross_gas_ic peak_dual_mask;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
cp "$base/runs/peak_dual_l14_1776485/registration.json" .
(cd "$base/runs/peak_dual_l14_1776485";grep '  registration.json$' inputs.sha256 |sha256sum --strict --status -c -)
sha256sum *.py registration.json q/inputs.sha256 l/inputs.sha256 > inputs.sha256
for d in q l;do
    (cd "$d";grep -E '  ic[0-9]+/ic_(deltab|velb[xyz]|pvar_[0-9]+|refmap)$' inputs.sha256 |sha256sum --strict --status -c -)
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB peak_cross_gas_ic.py > summary.json
"$py" -IsB peak_dual_mask.py inputs > masks.json
sha256sum ic*/ic_* > fields.sha256
test "$(wc -l < fields.sha256)" -eq 70
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 12884901888
sha256sum inputs.sha256 fields.sha256 job.sbatch revision.txt output_policy.txt summary.json masks.json > artifacts.sha256
echo CROSS_GAS_IC_VERIFIED > COMPLETE
