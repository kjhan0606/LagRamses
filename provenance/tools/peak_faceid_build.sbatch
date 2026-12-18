#!/bin/bash
#SBATCH --job-name=rar-faceid-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_faceid_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_faceid_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_faceid_build.sbatch")
ref=$base/builds/peak_limited_1780300
(cd "$ref"; grep -Fxq LIMITED_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
out=$base/builds/peak_faceid_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cp "$ref"/{wrapper.f90,kernel.o,caller.o,peak_face_kernel.mod} .
mkdir -p patch/lagRamses
cp "$base/builds/peak_eint_stage_1779989/patch/lagRamses/amr_index.h" patch/lagRamses/
for name in peak_faceid_decls.inc peak_faceid_capture.inc; do
    git -C "$repo" show "$rev:provenance/tools/$name" > "$name"
done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -B - "$ref" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys
ref = Path(sys.argv[1])
s = Path('wrapper.f90').read_text()
replacements = [
    ('use amr_commons, only: myid,nstep_coarse,active',
     'use amr_commons, only: myid,nstep_coarse,active,xg,ncoarse\n  use hydro_commons, only: uold\n#include "amr_index.h"'),
    ('  if(nvar/=18.or.slope_type/=1',
     Path('peak_faceid_decls.inc').read_text() +
     "  if(icoarse_max/=icoarse_min.or.jcoarse_max/=jcoarse_min.or.kcoarse_max/=kcoarse_min)error stop 'coarse box'\n" +
     '  if(nvar/=18.or.slope_type/=1'),
    ('        ! Signed sums of both words of each boundary flux and theta.',
     Path('peak_faceid_capture.inc').read_text() +
     '        ! Signed sums of both words of each boundary flux and theta.'),
]
for old, new in replacements:
    if s.count(old) != 1:
        raise ValueError(f'Expected unique wrapper anchor: {old}')
    s = s.replace(old, new)
Path('wrapper.f90').write_text(s)
lines = (ref/'build.log').read_text().splitlines()
compile_cmd = shlex.split(lines[1])
link_cmd = shlex.split(lines[6])
for cmd in (compile_cmd, link_cmd):
    print(shlex.join(cmd), flush=True)
    subprocess.run(cmd, check=True)
PY
grep -aFq PEAK_FACE_ID ramses_final3d
sha256sum job.sbatch revision.txt compiler.txt build.log wrapper.f90 peak_faceid_*.inc \
    patch/lagRamses/amr_index.h caller.o kernel.o wrapper.o ramses_final3d "$ref/artifacts.sha256" > artifacts.sha256
printf '%s\n' FACEID_BUILD_VERIFIED > COMPLETE
