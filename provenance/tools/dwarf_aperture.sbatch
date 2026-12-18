#!/bin/bash
#SBATCH --job-name=rar-dwarf-ap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_aperture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_aperture_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_aperture.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/dwarf_aperture_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Read one existing dwarf parent snapshot. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
n=${2:?}
case "$n" in
256) catdir=$base/dwarf_catalog_1756883
     trace=$base/dwarf_trace_all_1756982
     snap=/gpfs/kjhan/RAR_QUMOND/runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5 ;;
512) [[ ${3:?catalogue} =~ ^[0-9]+$ && ${4:?trace} =~ ^[0-9]+$ ]]
     catdir=$base/dwarf_catalog_$3
     trace=$base/dwarf_trace_all_$4
     grep -Fxq "$rev" "$trace/revision.txt"
     grep -Fxq "$rev" "$catdir/revision.txt"
     grep -Fxq "$(sha256sum "$catdir/artifacts.sha256")" "$trace/parents.sha256"
     snap=$(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B -c 'import json,sys; m=json.load(open(sys.argv[1])); assert abs(m["aexp"]-1)<1e-8 and m["particle_count"]==512**3; print(m["snapshot"])' "$catdir/products/summary.json") ;;
*) exit 2 ;;
esac
grep -Fxq "DWARF_TRACE_${n}_VERIFIED" "$trace/COMPLETE"
grep -Fxq "DWARF_CATALOG_${n}_VERIFIED" "$catdir/COMPLETE"
(cd "$catdir"; sha256sum -c --status artifacts.sha256)
(cd "$trace"; sha256sum -c --status artifacts.sha256)
grep -F "  $snap" "$catdir/parents.sha256" > parents.sha256
test "$(wc -l < parents.sha256)" -eq 1
sha256sum "$trace"/products/{traces.npz,groups.csv,centers.json} "$catdir/products/summary.json" >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/dwarf_aperture.py "$snap" "$catdir/products" "$trace/products" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_APERTURE_COMPLETE > COMPLETE
