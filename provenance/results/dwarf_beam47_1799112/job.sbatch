#!/bin/bash
#SBATCH --job-name=rar-dw-47
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_beam47_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_beam47_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/dwarf_beam47.sbatch)
out=$base/analysis/dwarf_beam47_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show dwarf_beam_plan_2026-12-21.md >plan.md
echo 'Recompute static fields from DDO 47 images beyond the velocity apertures. No observed velocities or snapshots. 512 MiB budget.' >policy.txt
show tools/dwarf_beam47.py >task.py
show results/ddo47_inputs/maps.sha256 >maps.sha256
for f in DDO47_NA_X0_P_R.FITS DDO47_R_X0_P_R.FITS;do
    ln -s "$root/data/littlethings/ddo47/$f" .
done
sha256sum --strict --status -c maps.sha256
show results/dwarf_radial_1799076/profiles.csv >profiles.csv
show results/dwarf_radial_1799076/artifacts.sha256|awk '$2=="profiles.csv"'|sha256sum --strict --status -c -
py=/home/kjhan/miniconda3/bin/python
mkdir -p provenance/tools
"$py" -IsB - "$repo" "$rev" <<'PY'
import ast
from pathlib import Path
from subprocess import check_output
import sys
repo,rev=sys.argv[1:]
def git(*args):
    return check_output(["git","-C",repo,*args])
available = set(git("ls-tree","--name-only",rev+":provenance/tools").decode().splitlines())
todo = {"ddo168_field", "rar_apertures"}
done = set()
while todo:
    key = todo.pop()
    name = key+".py"
    if key in done or name not in available:
        continue
    done.add(key)
    p = Path("provenance/tools")/name
    p.write_bytes(git("show",rev+":"+str(p)))
    for node in ast.walk(ast.parse(p.read_bytes())):
        if isinstance(node,ast.ImportFrom) and node.module:
            todo.add(node.module.split(".")[0])
        if isinstance(node,ast.Import):
            todo.update(a.name.split(".")[0] for a in node.names)
PY
export MPLCONFIGDIR="$out/mpl"
sha256sum revision.txt job.sbatch policy.txt plan.md task.py provenance/tools/*.py *.FITS maps.sha256 profiles.csv >inputs.sha256
"$py" -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt plan.md inputs.sha256 summary.json progress.txt maps.npz curves.csv >artifacts.sha256
echo DWARF_BEAM47_VERIFIED >COMPLETE
