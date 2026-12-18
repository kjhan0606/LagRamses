#!/bin/bash
#SBATCH --job-name=rar-dwarf-restore-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_restore_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_restore_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=$base/builds/1259620
rev=$1
old=fd43ea8eaa988e08ac51111c0665e44e9f918b6c
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_restore_build.sbatch")
root=$base/builds/dwarf_restore_build_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$old" > base_revision.txt
src=patch/lagRamses/restore_hdf5.f90
git -C "$repo" archive "$old" "$src" patch/lagRamses/amr_index.h | tar xf -
git -C "$repo" diff "$rev^" "$rev" -- "$src" > extent.patch
grep -q 'full periodic Hilbert extent' extent.patch
patch --batch --fuzz=0 -p1 < extent.patch
obj=/home/kjhan/BackUP/rar/build/qumond_fix_cpu_20261103/bin
(cd "$obj"; sha256sum --strict --status -c "$ref/executable.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
sha256sum "$obj"/*.{o,mod} "$ref/make.log" > inherited.sha256
/home/kjhan/miniconda3/bin/python -B - "$ref" "$obj" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex,subprocess,sys
ref,obj=map(Path,sys.argv[1:])
log=(ref/'make.log').read_text().splitlines()
def command(s):
    return shlex.split(next(line for line in log if line.startswith('mpiifx ') and s in line))
def run(args):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
link=command(' -o ramses_final3d ')
assert link.count('restore_hdf5.o')==1
for j,v in enumerate(link):
    if v.endswith('.o'): link[j]=str(obj/v)
run(link)
for file,name in [(obj/'ramses_final3d','original'),('ramses_final3d','relinked')]:
    run(['objcopy','-O','binary','--only-section=.text',str(file),name])
run(['cmp','original','relinked'])
args=command(' -o restore_hdf5.o')
args=[v.replace('../patch/','patch/') for v in args]
run(args[:1]+['-I'+str(obj)]+args[1:])
link[link.index(str(obj/'restore_hdf5.o'))]='restore_hdf5.o'
run(link)
PY
sha256sum --strict --status -c inherited.sha256
sha256sum inherited.sha256 revision.txt base_revision.txt job.sbatch compiler.txt build.log extent.patch patch/lagRamses/* restore_hdf5.o ramses_final3d > artifacts.sha256
echo DWARF_RESTORE_RELINK_VERIFIED > COMPLETE
