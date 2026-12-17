#!/bin/bash
#SBATCH --job-name=rar-sink-popiii-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_popiii_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_popiii_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_sink_popiii_build.sbatch")
donor=$base/builds/qumond_g434_fft_1764118
objects=$base/builds/paired_fft_1760792/source/bin
module_dir=$base/runs/rar_hilbert_restore_1763964
printf '%s  %s\n' \
  61c067ece7d2334dab28fdb0fc35bebe58ec66e60af2ec9984e5f9924eda7e4e "$module_dir/poisson_commons.mod" \
  61db577a4dfbfa4c398116543402b62baa0af943a8d3e2bca5c597e23edafa2a "$module_dir/qumond_composite_runtime.mod" | sha256sum --strict --status -c
(cd "$donor"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256; sha256sum --strict --status -c reference_objects.sha256)
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 2147483648
out=$base/builds/g434_sink_popiii_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
mkdir -p patch/lagRamses tests/load_balance
for f in amr_index.h particle_tree.kjhan.f90 sink_particle.kjhan.f90 stellar_ramses_runtime.f90 rar_popiii.inc rar_popiii_constants.inc; do git -C "$repo" show "$revision:patch/lagRamses/$f" > "patch/lagRamses/$f"; done
git -C "$repo" show "$revision:tests/load_balance/test_particle_tree_append.f90" > tests/load_balance/test_particle_tree_append.f90
git -C "$repo" show "$revision:provenance/tools/test_rar_popiii.f90" > tests/load_balance/test_rar_popiii.f90
cmp patch/lagRamses/amr_index.h "$donor/patch/lagRamses/amr_index.h"
# Runtime source is deliberately recompiled from the recorded revision; the
# donor source checksum is retained for a reviewer to inspect the difference.
donor_runtime=$objects/../patch/lagRamses/stellar_ramses_runtime.f90
printf '%s  %s\n' d46cce02e994c87726188a7eee84e8ba7bdf8baaa01bd5c57361759be00c08d7 "$donor_runtime" | sha256sum --strict --status -c
sha256sum "$donor_runtime" > donor_runtime.sha256
popdata=$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii_data.inc
printf '%s  %s\n' e8c8a899a64f96af25f8a7d624a754f16f805d1244a1615b9a7fd1e4915ec641 "$popdata" | sha256sum --strict --status -c
prior_p3=$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii.inc
printf '%s  %s\n' 12ce4b06fc3481a8419bd4abdb7d2d623364aea0824da7d86e93aa44447d4b63 "$prior_p3" | sha256sum --strict --status -c
sha256sum "$prior_p3" > prior_popiii.sha256
cp "$popdata" patch/lagRamses/rar_popiii_data.inc
printf '%s\n' 'Isolated CPU Pop III-enabled build and 1/2-thread linked-list unit checks. No simulation snapshots or backups. Reserve 2 GiB.' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt donor_runtime.sha256 prior_popiii.sha256 patch/lagRamses/* tests/load_balance/*.f90 > inputs.sha256
sha256sum "$module_dir"/{poisson_commons,qumond_composite_runtime}.mod >> inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE
mpiifx --version > compiler.txt
cmp compiler.txt "$donor/compiler.txt"
/home/kjhan/miniconda3/bin/python - "$donor" "$objects" "$module_dir" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex
import subprocess
import sys

donor,objects,module_dir=map(Path,sys.argv[1:])
make=(objects.parent.parent/'make.log').read_text().splitlines()
template=shlex.split(next(x for x in make if x.startswith('mpiifx ') and '-c ../patch/lagRamses/sink_particle.kjhan.f90' in x))
flags=template[:template.index('-c')]
flags[flags.index('-I../patch/lagRamses')]='-Ipatch/lagRamses'
flags.insert(1,'-I'+str(module_dir))
flags.append('-I'+str(objects))
for unit in ('particle_tree.kjhan','sink_particle.kjhan','stellar_ramses_runtime'):
    extra=['-DRAR_POPIII'] if unit=='stellar_ramses_runtime' else []
    command=flags+extra+['-c','patch/lagRamses/'+unit+'.f90','-o',unit+'.o']
    print(shlex.join(command),flush=True)
    subprocess.run(command,check=True)
for name in ('test_particle_tree_append','test_rar_popiii'):
    command=flags+['-c','tests/load_balance/'+name+'.f90','-o',name+'.o']
    print(shlex.join(command),flush=True)
    subprocess.run(command,check=True)
link=shlex.split(next(x for x in (donor/'build.log').read_text().splitlines() if x.startswith('mpiifx ') and ' -o ramses_final3d ' in x))
replaced={'particle_tree.kjhan.o','sink_particle.kjhan.o','stellar_ramses_runtime.o'}
for i,arg in enumerate(link):
    if Path(arg).name in replaced:
        link[i]=Path(arg).name
        replaced.remove(Path(arg).name)
    elif arg.endswith('.o') and not Path(arg).is_absolute():
        link[i]=str(donor/arg)
if replaced: raise ValueError('Missing replacement objects: '+repr(replaced))
print(shlex.join(link),flush=True)
subprocess.run(link,check=True)
for name in ('test_particle_tree_append','test_rar_popiii'):
    unit=link.copy()
    for i,arg in enumerate(unit):
        if Path(arg).name=='ramses.o':
            unit[i]=name+'.o'
            break
    else: raise ValueError('Missing RAMSES main object')
    unit[unit.index('-o')+1]=name
    print(shlex.join(unit),flush=True)
    subprocess.run(unit,check=True)
PY
for threads in 1 2; do
  OMP_NUM_THREADS=$threads ./test_particle_tree_append > "unit_${threads}.log" 2>&1
  grep -Fq 'PASS: reset and append particle-tree descent' "unit_${threads}.log"
done
OMP_NUM_THREADS=1 ./test_rar_popiii > popiii_unit.log 2>&1
grep -Eq 'RAR_POPIII_SPLIT_MAX_REL[[:space:]]+[^[:space:]]+[[:space:]]+PASS' popiii_unit.log
sha256sum --strict --status -c inputs.sha256
grep -aFq RAR_POPIII_V1 ramses_final3d
sha256sum inputs.sha256 compiler.txt build.log ramses_final3d particle_tree.kjhan.o sink_particle.kjhan.o stellar_ramses_runtime.o test_particle_tree_append test_rar_popiii unit_1.log unit_2.log popiii_unit.log > artifacts.sha256
printf '%s\n' SINK_POPIII_BUILD_AND_UNIT_VERIFIED > COMPLETE
