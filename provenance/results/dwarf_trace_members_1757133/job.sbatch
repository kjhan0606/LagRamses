#!/bin/bash
#SBATCH --job-name=rar-dwarf-cores
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_trace_members_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_trace_members_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
n=256
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_trace_members.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/dwarf_trace_members_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'Read existing 256 snapshot, HOP and trace data. No simulation dumps, backups or ICs. n=%s free_bytes=%s\n' "$n" "$free" > output_policy.txt
src=$base/dwarf_trace_all_1756982
cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_trace_all_1756982/artifacts.sha256")
grep -Fxq DWARF_TRACE_256_VERIFIED "$src/COMPLETE"
(cd "$src";sha256sum -c --status artifacts.sha256)
cp "$src/parents.sha256" parents.sha256
sha256sum "$src"/{COMPLETE,artifacts.sha256,revision.txt,products/{centers.json,groups.csv,traces.npz}} >> parents.sha256
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{dwarf_trace_members,lcdm_z0_candidate_lagrangian_trace,lcdm_z0_center_sensitivity,rar_dwarf_rank}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONOPTIMIZE=0
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/dwarf_trace_members.py "$base/.." products > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_MEMBERS_256_VERIFIED > COMPLETE
