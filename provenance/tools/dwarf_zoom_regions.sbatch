#!/bin/bash
#SBATCH --job-name=rar-dwarf-size
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_zoom_regions_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_zoom_regions_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
n=${2:?resolution}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_zoom_regions.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/dwarf_zoom_regions_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'Read archived halo traces only. No simulation dumps, backups or ICs. n=%s free_bytes=%s\n' "$n" "$free" > output_policy.txt
if [[ "$n" == 256 ]]; then
    src=$base/dwarf_trace_all_1756982
    cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_trace_all_1756982/artifacts.sha256")
else
    test "$n" == 512
    [[ ${3:?trace job} =~ ^[0-9]+$ ]]
    src=$base/dwarf_trace_all_$3
fi
grep -Fxq DWARF_TRACE_${n}_VERIFIED "$src/COMPLETE"
expected=5390a437e1635ba661133b690e514dadf2c72011
if [[ $n == 512 ]]; then expected=$rev; fi
grep -Fxq "$expected" "$src/revision.txt"
(cd "$src";sha256sum -c --status artifacts.sha256)
sha256sum "$src"/{COMPLETE,artifacts.sha256,revision.txt,products/{centers.json,groups.csv,traces.npz}} > parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{dwarf_enclosure,dwarf_zoom_regions,rar_dwarf_rank}.py provenance/results/ddo47_buffer_1756732/products/region_4_{4,8}.ini provenance/results/g1059_phase_1756836/products | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONOPTIMIZE=0
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/dwarf_zoom_regions.py "$n" "$src/products" products > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_REGIONS_${n}_VERIFIED > COMPLETE
