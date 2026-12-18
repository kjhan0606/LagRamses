#!/bin/bash
#SBATCH --job-name=rar-vel-swap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_velocity_swap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_velocity_swap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_velocity_swap_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_velocity_swap.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/astra_peak_dual_reference_1781562" q
ln -s "$base/runs/peak_ledger_run_1781289" l
ln -s l lcdm
grep -Fxq REFERENCE_DUAL_MASK_STEP_VERIFIED q/COMPLETE
grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' l/COMPLETE
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 17179869184
echo "L8 through L14 gas velocities only. No simulations, dumps or backups. Budget 3 GiB, free bytes $free." > output_policy.txt
for name in peak_cross_gas_ic peak_dual_mask;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
cp "$base/runs/astra_peak_dual_reference_1781562/registration.json" .
(cd "$base/runs/astra_peak_dual_reference_1781562";grep '  registration.json$' inputs.sha256 |sha256sum --strict --status -c -)
sha256sum *.py registration.json q/inputs.sha256 l/calibrated.sha256 > inputs.sha256
for d in q l;do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256)
    manifest=inputs.sha256
    if [[ $d == l ]];then manifest=calibrated.sha256;fi
    (cd "$d";grep -E '  ic[0-9]+/ic_(deltab|velb[xyz]|pvar_[0-9]+|refmap)$' "$manifest" |sha256sum --strict --status -c -)
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB peak_cross_gas_ic.py velocity_only > summary.json
"$py" -IsB peak_dual_mask.py inputs > masks.json
sha256sum ic*/ic_* > fields.sha256
test "$(wc -l < fields.sha256)" -eq 70
cmp masks.json q/masks.json
sha256sum --strict --status -c inputs.sha256 fields.sha256
test "$(du -sb .|cut -f1)" -lt 3221225472
sha256sum job.sbatch revision.txt output_policy.txt inputs.sha256 fields.sha256 summary.json masks.json > artifacts.sha256
echo VELOCITY_SWAP_VERIFIED > COMPLETE
