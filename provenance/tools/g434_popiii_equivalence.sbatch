#!/bin/bash
#SBATCH --job-name=rar-popiii-equiv
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_equivalence_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_equivalence_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass committed revision}
build=$base/builds/g434_sink_popiii_1767069
prior=$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii.inc
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_equivalence.sbatch")
(cd "$build"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
printf '%s  %s\n' 12ce4b06fc3481a8419bd4abdb7d2d623364aea0824da7d86e93aa44447d4b63 "$prior" | sha256sum --strict --status -c
out=$base/runs/g434_popiii_equivalence_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
mkdir prior current
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
for d in prior current; do
  git -C "$repo" show "$revision:provenance/tools/g434_popiii_equivalence.f90" > "$d/driver.f90"
  cp "$build/patch/lagRamses/rar_popiii_constants.inc" "$d/"
  cp "$build/patch/lagRamses/rar_popiii_data.inc" "$d/"
done
cp "$prior" prior/rar_popiii.inc
cp "$build/patch/lagRamses/rar_popiii.inc" current/rar_popiii.inc
printf '%s\n' 'CPU unit comparison of 45 fixed Pop III time intervals; no simulation snapshots or backups.' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt prior/* current/* > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python - "$build" <<'PY' > build.log 2>&1
from pathlib import Path
import shlex,subprocess,sys
build=Path(sys.argv[1]); lines=(build/'build.log').read_text().splitlines()
compile_cmd=shlex.split(next(x for x in lines if x.startswith('mpiifx ') and '-c tests/load_balance/test_rar_popiii.f90' in x))
link=shlex.split(next(x for x in lines if x.startswith('mpiifx ') and ' -o test_rar_popiii ' in x))
for case in ('prior','current'):
    command=compile_cmd[:compile_cmd.index('-c')]
    command=[('-I'+str(build/'patch/lagRamses')) if x=='-Ipatch/lagRamses' else x for x in command]
    command.insert(1,'-I'+str(Path(case).resolve()))
    command+=['-c',case+'/driver.f90','-o',case+'/driver.o']
    print(shlex.join(command),flush=True);subprocess.run(command,check=True)
    cmd=[]
    for x in link:
        if x=='test_rar_popiii.o': x=case+'/driver.o'
        elif x=='test_rar_popiii': x=case+'/driver'
        elif x.endswith('.o') and not Path(x).is_absolute(): x=str(build/x)
        cmd.append(x)
    print(shlex.join(cmd),flush=True);subprocess.run(cmd,check=True)
PY
for case in prior current; do "$case/driver" > "$case/result.txt"; test "$(wc -l < "$case/result.txt")" = 45; done
cmp prior/result.txt current/result.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 build.log prior/result.txt current/result.txt > artifacts.sha256
printf '%s\n' POPIII_45_INTERVAL_BITWISE_EQUIVALENT > COMPLETE
