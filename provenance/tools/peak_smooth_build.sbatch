#!/bin/bash
#SBATCH --job-name=rar-q8-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_smooth_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_smooth_build_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_smooth_build.sbatch")
ref=$base/builds/qumond_peak_l13_inventory_1772594
fft=$base/builds/qumond_g434_fft_1763875
orig=$base/builds/qumond_g434_fft_1764118
for dir in "$ref" "$fft" "$orig";do
    (cd "$dir";test -f COMPLETE;sha256sum --strict --status -c artifacts.sha256)
done
root=$base/builds/peak_smooth_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Compile and compare only. No simulation outputs. Budget 1 GiB." > policy.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
git -C "$repo" archive 5963f8f0806f9c3682709b087d125e3d1dc641e3 patch/lagRamses/{amr_index.h,qumond_composite.f90} | tar xf -
src=patch/lagRamses/qumond_composite.f90
cmp "$src" "$orig/$src"
git -C "$repo" show "$rev:provenance/tools/peak_smoother.inc" > patch/lagRamses/smoother.inc
cp "$ref/qumond_composite_runtime.o" .
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
read -ra compile < <(grep '^mpiifx .* -o qumond_composite.o$' "$fft/build.log")
read -ra link < <(grep '^mpiifx .* -o ramses_final3d ' "$ref/build.log")
test "${compile[0]}" = mpiifx
test "${link[0]}" = mpiifx
n=0
for i in "${!link[@]}";do
    if [[ ${link[i]} == "$orig/qumond_composite.o" ]];then link[i]=qumond_composite.o;n=$((n+1));fi
done
test "$n" = 1
"${compile[@]}"
/home/kjhan/miniconda3/bin/python -IsB - "$orig/qumond_composite.o" <<'PY'
from pathlib import Path
import re, sys
def normalized(path):
    data=Path(path).read_bytes()
    cleaned,count=re.subn(rb"\x00ifx[A-Za-z0-9]{6}\.i90\x00", b"IFX_FILENAME", data)
    assert count==1
    return cleaned
assert normalized("qumond_composite.o")==normalized(sys.argv[1])
PY
cp "$orig/qumond_composite.o" .
"${link[@]}"
cmp ramses_final3d "$ref/ramses_final3d"
echo '13c09acab6d3087658cde114b9540e25c3df7333fe881cfae21e577a9ed041e9  ramses_final3d' | sha256sum -c -
mv ramses_final3d reference
sed -i '/^    ! One fixed damped Jacobi correction/,/^    z=z+(2d0\/3d0)/c\#include "smoother.inc"' "$src"
grep -Fxq '#include "smoother.inc"' "$src"
"${compile[@]}" -DTEST_DEGREE=8
"${link[@]}"
if cmp -s reference ramses_final3d;then exit 1;fi
printf '%s ' "${compile[@]}" -DTEST_DEGREE=8 > compile.txt
printf '%s ' "${link[@]}" > link.txt
sha256sum "$ref/artifacts.sha256" "$fft/artifacts.sha256" "$orig/artifacts.sha256" patch/lagRamses/* > inputs.sha256
sha256sum job.sbatch revision.txt compiler.txt policy.txt compile.txt link.txt inputs.sha256 reference ramses_final3d qumond_composite.o > artifacts.sha256
echo Q8_RELINK_VERIFIED > COMPLETE
