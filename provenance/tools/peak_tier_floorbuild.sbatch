#!/bin/bash
#SBATCH --job-name=rar-t14-floorbuild
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_floorbuild_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_floorbuild_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/peak_tier_floorbuild.sbatch)
out=$base/builds/peak_tier_floorbuild_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 4294967296
ref=$base/builds/lcdm_merged_inventory_1772767
(cd "$ref";grep -Fxq MERGED_INVENTORY_BUILD_VERIFIED COMPLETE
 grep -Fxq 7d29fe97eb4c3e470c1ec166582a4129fbab947d revision.txt
 sha256sum --strict --status -c artifacts.sha256)
echo "3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7  $ref/ramses_final3d" |sha256sum --strict --status -c -
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version >compiler.txt
cmp compiler.txt "$ref/compiler.txt"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Isolated CPU relink. No evolution or dumps. Budget 2 GiB." >policy.txt
old=$base/builds/peak_tier_mapbuild_1800178
cmp "$old/artifacts.sha256" <(show provenance/results/peak_tier_mapbuild_1800178/artifacts.sha256)
(cd "$old"; sha256sum --strict --status -c artifacts.sha256 products.sha256)
cmp "$old/init_refine.f90" <(show patch/cuRamses/init_refine.f90)
src=patch/lagRamses/flag_utils.kjhan.f90
git -C "$repo" show "dc1f2173e99278085301d8cc63d55900778cd057:$src" >flag_utils.kjhan.f90
cmp flag_utils.kjhan.f90 "$base/runs/rar_hilbert_restore_1763964/$src"
git -C "$repo" diff --no-ext-diff -U2 20eac218b802384fed4f73dd33260eaf7b61978b "$rev" -- "$src" >floor.patch
patch --fuzz=0 flag_utils.kjhan.f90 <floor.patch
mkdir -p patch/lagRamses
cp "$ref/patch/lagRamses/amr_index.h" patch/lagRamses/
src=patch/lagRamses/amr_step.jaehyun.f90
git -C "$repo" show "dc1f2173e99278085301d8cc63d55900778cd057:$src" >amr_step.jaehyun.f90
cmp amr_step.jaehyun.f90 "$base/runs/rar_hilbert_restore_1763964/$src"
git -C "$repo" diff --no-ext-diff -U4 20eac218b802384fed4f73dd33260eaf7b61978b "$rev" -- "$src" >step.patch
patch --fuzz=0 amr_step.jaehyun.f90 <step.patch
git -C "$repo" show dc1f2173e99278085301d8cc63d55900778cd057:patch/lagRamses/bimond_rational.f90 >bimond_rational.f90
cmp bimond_rational.f90 "$base/runs/rar_hilbert_restore_1763964/patch/lagRamses/bimond_rational.f90"
export OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IB - "$ref" "$old" >build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys
ref = Path(sys.argv[1])
lines = (ref/"build.log").read_text().splitlines()
compile = shlex.split(next(s for s in lines if " -c diag_eint.f90 " in s))
link = shlex.split(next(s for s in lines if " -o ramses_final3d " in s))
for i,arg in enumerate(link):
    if arg.endswith(".o") and not Path(arg).is_absolute():
        link[i] = str(ref/arg)
idx, = [i for i,a in enumerate(link) if Path(a).name=="init_refine.o"]
old=Path(sys.argv[2])
link[idx]=str(old/"init_refine.o")
idx, = [i for i,a in enumerate(link) if Path(a).name=="flag_utils.kjhan.o"]
with open("objects.sha256","w") as f:
    subprocess.run(["sha256sum",*[p for p in link if p.endswith(".o")]],stdout=f,check=True)
def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
run(link)
run(["cmp","ramses_final3d",str(old/"ramses_final3d")])
Path("ramses_final3d").rename("original")
run(compile[:compile.index("-c")]+["-c","flag_utils.kjhan.f90","-o","flag_utils.kjhan.o"])
link[idx] = "flag_utils.kjhan.o"
idx, = [i for i,a in enumerate(link) if Path(a).name=="amr_step.jaehyun.o"]
run(compile[:compile.index("-c")]+["-c","amr_step.jaehyun.f90","-o","amr_step.jaehyun.o"])
link[idx]="amr_step.jaehyun.o"
run(link)
PY
grep -aFq RAR_GRAFIC_INIT_REFMAP_V1 ramses_final3d
sha256sum --strict --status -c objects.sha256
grep -aFq RAR_GRAFIC_FLOOR_V2 ramses_final3d
sha256sum original amr_step.jaehyun.o flag_utils.kjhan.o ramses_final3d >products.sha256
sha256sum job.sbatch revision.txt compiler.txt policy.txt step.patch amr_step.jaehyun.f90 bimond_rational.f90 floor.patch flag_utils.kjhan.f90 build.log objects.sha256 products.sha256 >artifacts.sha256
echo TIER_FLOOR_LINK_VERIFIED >COMPLETE
