#!/bin/bash
#SBATCH --job-name=rar-reflux-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reflux_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reflux_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reflux_build.sbatch")
ref=$base/builds/lcdm_merged_inventory_1772767
flux=$base/builds/peak_limited_1780300
testcase=$base/analysis/peak_reflux_1780560
for d in "$ref" "$flux" "$testcase";do (cd "$d";sha256sum --strict --status -c artifacts.sha256);done
grep -Fxq REFLUX_FIXTURES_VERIFIED "$testcase/COMPLETE"
cmp "$ref/ramses_final3d" "$base/runs/peak_pilot_l14_1775743_l_match_1776256/ramses_final3d"
out=$base/builds/peak_reflux_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$flux"/{caller.o,kernel.f90} .
cmp kernel.f90 "$testcase/peak_face_kernel.f90"
mkdir -p patch/lagRamses
cp "$ref/patch/lagRamses/amr_index.h" patch/lagRamses/
sed '/^program check_reflux/,$d' "$testcase/peak_reflux.f90" > interface.f90
git -C "$repo" show "$rev:provenance/tools/peak_reflux_shadow.inc" > body.inc
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -IsB - "$ref" "$flux" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys
ref, flux = map(Path,sys.argv[1:])
src = (flux/"wrapper.f90").read_text().split("  ! Single thread,")[0]
assert "call unsplit" not in src
start = src.index("  use amr_commons, only:")
src = src[:start]+"""  use amr_commons, only: active,dtnew,ncoarse,nstep_coarse,myid,son
  use hydro_commons, only: uold
  use poisson_commons, only: f
  use morton_hash, only: morton_nbor_grid,morton_nbor_cell
  use peak_reflux, only: interface_flux
  use peak_face_kernel, only: kick
#include "amr_index.h"
"""+src[src.index("  implicit none",start):]
Path("wrapper.f90").write_text(src+Path("body.inc").read_text())
lines=(flux/"build.log").read_text().splitlines()
link=shlex.split((ref/"build.log").read_text().splitlines()[1])
idx,=[i for i,x in enumerate(link) if Path(x).name=="godunov_fine.kjhan.o"]
assert link[idx] in shlex.split(lines[2])
link[idx:idx+1]=["caller.o","wrapper.o","interface.o","kernel.o"]
link[link.index("diag_eint.o")]=str(ref/"diag_eint.o")
for cmd in (shlex.split(lines[0]),["ifx","-O2","-fp-model","strict","-c","interface.f90"],shlex.split(lines[1]),link):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
PY
cmp kernel.o "$flux/kernel.o"
grep -aFq PEAK_REFLUX ramses_final3d
sha256sum job.sbatch revision.txt compiler.txt build.log *.f90 *.o patch/lagRamses/amr_index.h ramses_final3d "$ref/artifacts.sha256" "$flux/artifacts.sha256" "$testcase/artifacts.sha256" > artifacts.sha256
echo REFLUX_SHADOW_BUILD_VERIFIED > COMPLETE
