#!/bin/bash
#SBATCH --job-name=rar-p3-energy-test-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_energy_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_energy_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_energy_build.sbatch")
prior=$base/builds/g434_popiii_restart_experimental_1767086
basebuild=$base/builds/g434_sink_popiii_1767069
src=$base/builds/paired_fft_1760792/source/patch/cuRamses/update_time.f90
(cd "$prior"; grep -Fxq RAR_POPIII_RESTART_FIXTURE_TEST_BUILD_ONLY COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
printf '%s  %s\n' 599d442bab968f9be47bb8a3decce18d1e10ee93c29e10dd07db5611fb0fd524 "$src" | sha256sum --strict --status -c
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/builds/g434_popiii_restart_energy_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_energy_overlay.py" > overlay.py
cp "$src" update_time.original.f90
python3 -EB overlay.py update_time.original.f90 update_time.f90
printf '%s\n' 'Fixture-only single-rank energy diagnostic restart experiment. Not for production; build only; no snapshots.' > output_policy.txt
sha256sum job.sbatch revision.txt overlay.py update_time.original.f90 update_time.f90 output_policy.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mpiifx --version > compiler.txt
cmp compiler.txt "$basebuild/compiler.txt"
/home/kjhan/miniconda3/bin/python - "$prior" "$basebuild" <<'PY' > build.log 2>&1
from pathlib import Path
import shlex,subprocess,sys
prior,basebuild=map(Path,sys.argv[1:]); lines=(prior/'build.log').read_text().splitlines()
old=shlex.split(next(x for x in lines if x.startswith('mpiifx ') and '-c patch/lagRamses/amr_parameters.jaehyun.f90' in x))
flags=old[:old.index('-c')]
flags=[('-I'+str(prior/'patch/lagRamses')) if x=='-Ipatch/lagRamses' else x for x in flags]
flags=[('-I'+str(prior)) if x=='-I.' else x for x in flags]
cmd=flags+['-c','update_time.f90','-o','update_time.o']
print(shlex.join(cmd),flush=True);subprocess.run(cmd,check=True)
link=shlex.split(next(x for x in lines if x.startswith('mpiifx ') and ' -o ramses_final3d ' in x))
replaced=0
for i,arg in enumerate(link):
 if Path(arg).name=='update_time.o':link[i]='update_time.o';replaced+=1
 elif arg.endswith('.o') and not Path(arg).is_absolute():link[i]=str(prior/arg)
if replaced!=1:raise ValueError('Unexpected update_time object count')
print(shlex.join(link),flush=True);subprocess.run(link,check=True)
PY
sha256sum --strict --status -c inputs.sha256
grep -aFq RAR_RESTART_ENERGY_TEST_ONLY ramses_final3d
sha256sum inputs.sha256 compiler.txt build.log update_time.o ramses_final3d > artifacts.sha256
printf '%s\n' RAR_POPIII_RESTART_ENERGY_FIXTURE_BUILD_ONLY > COMPLETE
