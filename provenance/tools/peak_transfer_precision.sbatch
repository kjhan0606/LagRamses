#!/bin/bash
#SBATCH --job-name=rar-ic-round
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_transfer_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_transfer_precision_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=roundtrip
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_transfer_precision.sbatch)
out=$base/analysis/peak_transfer_precision_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only signed density and velocity comparison. Mode $mode. No simulations, snapshots or backups. 1 GiB budget." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_transfer_precision peak_signed_budget peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units lcdm_g434_trace_density qumond_parent_spectra lcdm_g434_music_replay;do
    show tools/$name.py >"$name.py"
done
src=$base/analysis/peak_signed_budget_1798583
grep -qx PEAK_SIGNED_BUDGET_VERIFIED "$src/COMPLETE"
(cd "$src";echo "3dd27ede3ec4f3dc93b51b30a4b8652afaa078de2a09272905dd4abe9eb51948  artifacts.sha256" | sha256sum --strict --status -c -
sha256sum --strict --status -c artifacts.sha256)
cmp "$src/peak_signed_budget.py" peak_signed_budget.py
cp "$src/bands.csv" previous.csv
ln -s "$base/initial_conditions/peak_reference_ic_1781020" reference
cmp reference/inputs.sha256 <(show results/peak_reference_ic_1781020/inputs.sha256)
cmp reference/artifacts.sha256 <(show results/peak_reference_ic_1781020/artifacts.sha256)
(cd reference;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
ln -s "$base/runs/peak_reference_epoch_1781089" q
ln -s "$base/runs/peak_reference_epoch_1781202" l
for b in q l;do
    cmp reference/wnoise_0008.bin "reference/$b/work/wnoise_0008.bin"
    for file in ic_deltab ic_velb{x,y,z};do
        cmp "reference/$b/ics/level_008/$file" "$b/ic8/$file"
    done
done
sha256sum revision.txt job.sbatch policy.txt *.py previous.csv reference/{inputs,artifacts}.sha256 {q,l}/ic8/ic_{deltab,velbx,velby,velbz} >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_transfer_precision.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json precision.csv >artifacts.sha256
echo PEAK_TRANSFER_PRECISION_VERIFIED >COMPLETE
