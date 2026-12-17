#!/bin/bash
#SBATCH --job-name=rar-p3-restart-test-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_experimental_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_experimental_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass full committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_experimental_build.sbatch")
build=$base/builds/g434_sink_popiii_1767069
amr=$base/builds/paired_fft_1760792/source/patch/lagRamses/amr_parameters.jaehyun.f90
init=$base/runs/rar_hilbert_restore_1763964/patch/lagRamses/init_time.kjhan.f90
(cd "$build"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
printf '%s  %s\n' 55485a74cd49df278025affb3a372cc086225b95d350b6cc31a822dc8aaea33e "$amr" 62a6d707b8bf438a0baf1e2bdedc0f8b9f8545bfb4af4ab07611d49f8cf0e598 "$init" | sha256sum --strict --status -c
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/builds/g434_popiii_restart_experimental_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_overlay.py" > overlay.py
cp "$amr" amr.original.f90
cp "$init" init.original.f90
cp "$build/patch/lagRamses/stellar_ramses_runtime.f90" runtime.original.f90
python3 -EB overlay.py patch/lagRamses amr.original.f90 init.original.f90 runtime.original.f90
cp "$build/patch/lagRamses/"{amr_index.h,rar_popiii.inc,rar_popiii_constants.inc,rar_popiii_data.inc} patch/lagRamses/
printf '%s\n' 'TEST ONLY: fixture-specific single-rank Newtonian restart study; not a production executable. Build only; no simulation snapshots.' > output_policy.txt
sha256sum job.sbatch revision.txt overlay.py *.original.f90 patch/lagRamses/* output_policy.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mpiifx --version > compiler.txt
cmp compiler.txt "$build/compiler.txt"
/home/kjhan/miniconda3/bin/python - "$build" <<'PY' > build.log 2>&1
from pathlib import Path
import shlex,subprocess,sys
build=Path(sys.argv[1]); lines=(build/'build.log').read_text().splitlines()
old=shlex.split(next(x for x in lines if x.startswith('mpiifx ') and '-c patch/lagRamses/sink_particle.kjhan.f90' in x))
flags=old[:old.index('-c')]
flags.insert(1,'-I.')
for unit in ('amr_parameters.jaehyun','init_time.kjhan','stellar_ramses_runtime'):
    extra=['-DRAR_POPIII'] if unit=='stellar_ramses_runtime' else []
    cmd=flags+extra+['-c','patch/lagRamses/'+unit+'.f90','-o',unit+'.o']
    print(shlex.join(cmd),flush=True);subprocess.run(cmd,check=True)
link=shlex.split(next(x for x in lines if x.startswith('mpiifx ') and ' -o ramses_final3d ' in x))
replaced={'amr_parameters.jaehyun.o','init_time.kjhan.o','stellar_ramses_runtime.o'}
for i,arg in enumerate(link):
    if Path(arg).name in replaced:
        link[i]=Path(arg).name;replaced.remove(Path(arg).name)
    elif arg.endswith('.o') and not Path(arg).is_absolute(): link[i]=str(build/arg)
if replaced: raise ValueError('Missing objects: '+repr(replaced))
print(shlex.join(link),flush=True);subprocess.run(link,check=True)
PY
sha256sum --strict --status -c inputs.sha256
grep -aFq RAR_POPIII_RESTART_TEST_ONLY ramses_final3d
sha256sum inputs.sha256 compiler.txt build.log ramses_final3d ./*.o ./*.mod > artifacts.sha256
printf '%s\n' 'RAR_POPIII_RESTART_FIXTURE_TEST_BUILD_ONLY' > COMPLETE
