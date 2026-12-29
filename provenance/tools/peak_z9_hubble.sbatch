#!/bin/bash
#SBATCH --job-name=rar-z9-hubble
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_hubble_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_hubble_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_hubble.sbatch)
out=$base/analysis/peak_z9_hubble_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Recompute physical rates using both H values. Rejected half-step for diagnostic only. No evolution or dumps.' >policy.txt
show tools/peak_z9_pair.sh >pair.sh
bash pair.sh "$repo" "$base"
roots=(q l)
test "$#" == 1
show results/peak_z9_volume_1893523/volume.json >reference.json
show results/peak_z9_volume_1893523/artifacts.sha256 |grep '  volume.json$' |sed 's/  volume.json$/  reference.json/' |sha256sum --strict --status -c -
ln -s "$base/runs/peak_z9_wide_parent9_half_crUBsdBa" failed
test -f failed/FAILED
test ! -e failed/COMPLETE
grep -Fxq 1797701 failed/jobid.txt
show results/peak_z9_diagnose_1893459/diagnostic.npz >diagnostic.npz
show results/peak_z9_diagnose_1893459/artifacts.sha256 |grep '  diagnostic.npz$' |sha256sum --strict --status -c -
show results/peak_z9_diagnose_1893459/inputs.sha256 | grep '  failed/' >rejected.sha256
grep -Fq '  failed/output_00001/data_00001.h5' rejected.sha256
sha256sum --strict --status -c rejected.sha256
for name in g451_expansion g451_box_expansion zoom_paired_ages lcdm_g434_trace_density \
    ramses_snapshot_units lcdm_g205_spatial_refinement_z49 g434_matched_density lcdm_g434_mode_pairs \
    rar_zoom_source analyze_qumond_spherical_reference peak_z9_flow peak_z9_peaks peak_z9_volume peak_z9_hubble;do
    show "tools/$name.py" >"$name.py"
done
show results/peak_z9_peaks_1798823/catalogue.npz >catalogue.npz
show results/peak_z9_peaks_1798823/artifacts.sha256 |grep '  catalogue.npz$' |sha256sum --strict --status -c -
show results/peak_linear_compare_1798822/modes.csv >modes.csv
show results/peak_linear_compare_1798822/gas.sha256 >gas.sha256
sha256sum --strict --status -c gas.sha256
readlink -f "${roots[@]}" failed >parents.txt
sha256sum reference.json rejected.sha256 diagnostic.npz job.sbatch policy.txt revision.txt parents.txt *.py pair.sh catalogue.npz modes.csv gas.sha256 >inputs.sha256
for root in "${roots[@]}";do
    sha256sum "$root"/{inputs,artifacts,logs}.sha256 "$root"/summary.json >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -sBu peak_z9_hubble.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt parents.txt inputs.sha256 progress.txt thresholds.json reference.json rejected.sha256 >artifacts.sha256
echo "INSTANTANEOUS_H_TEST ONLY. JOB 1797701 REMAINS REJECTED." >DIAGNOSTIC
