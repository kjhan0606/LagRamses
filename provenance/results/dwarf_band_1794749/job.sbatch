#!/bin/bash
#SBATCH --job-name=rar-dwarf-band
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_band_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_band_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/dwarf_band.sbatch)
root=$base/analysis/dwarf_band_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 1073741824
echo "Long-wave covariance on fixed 256 dwarf footprints. No evolution or snapshots. Allow 1 GiB. free_bytes=$free" >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
export MPLCONFIGDIR=$root/mpl
show results/dwarf_long_1794725/sensitivity.json >sensitivity.json
for name in dwarf_band dwarf_long qumond_parent_spectra lcdm_g434_music_replay; do show "tools/$name.py" >"$name.py";done
prior=$base/analysis/dwarf_gas_1794695
test "$(realpath "$prior/trace")" = "$base/analysis/dwarf_trace_all_1756982/products"
test "$(realpath "$prior/ref")" = "$base/initial_conditions/peak_reference_ic_1781020"
cmp "$prior/artifacts.sha256" <(show results/dwarf_gas_1794695/artifacts.sha256)
(cd "$prior";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$prior"/{measurements.csv,transfers.sha256} .
ln -s "$prior/trace" trace
ln -s "$prior/ref" ref
(cd ref;sha256sum --strict --status -c "$root/transfers.sha256")
sha256sum job.sbatch revision.txt *.py policy.txt sensitivity.json measurements.csv transfers.sha256 trace/traces.npz "$prior/artifacts.sha256" >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -IsB dwarf_band.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt dwarf_band.py inputs.sha256 policy.txt continuum.csv checks.json dwarf_gas.pdf dwarf_gas.png >artifacts.sha256
echo DWARF_BAND_CONTINUUM >COMPLETE
