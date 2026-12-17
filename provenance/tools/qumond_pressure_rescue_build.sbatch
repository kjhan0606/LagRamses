#!/bin/bash
#SBATCH --job-name=rar-q-pressure-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_rescue_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_rescue_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision with reviewed changes}
prior=${2:?parent revision before changes}
mode=${3:-rescue}
case "$mode" in rescue|baseline) ;; *) exit 2;; esac
runner=provenance/tools/qumond_pressure_rescue_build.sbatch
[[ $(git -C "$repo" rev-parse --verify "$rev^{commit}") == "$rev" ]]
[[ $(git -C "$repo" rev-parse --verify "$prior^{commit}") == "$prior" ]]
cmp "$0" <(git -C "$repo" show "$rev:$runner")
donor=$base/builds/qumond_g434_fft_1764118
restore=$base/runs/rar_hilbert_restore_1763964
mpi=$base/runs/qumond_mpi_stellar_1763434
objects=$base/builds/paired_fft_1760792/source/bin
parent=$base/runs/g434_qumond_parent_target_1766830
(cd "$donor"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
(cd "$restore"; grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$parent"; grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$donor/ramses_final3d" "$parent/ramses_final3d"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
root=$base/builds/qumond_pressure_rescue_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$prior" > prior_revision.txt
printf '%s\n' "$mode" > mode.txt
mkdir -p patch/lagRamses patch/cuRamses
cp "$restore/patch/lagRamses/"{poisson_commons.f90,qumond_composite_runtime.f90,amr_index.h} patch/lagRamses/
cp "$objects/../patch/lagRamses/output_amr.kjhan.f90" patch/lagRamses/
cp "$objects/../patch/cuRamses/godunov_fine.kjhan.f90" patch/cuRamses/
files=(patch/lagRamses/poisson_commons.f90 patch/lagRamses/qumond_composite_runtime.f90 \
       patch/lagRamses/output_amr.kjhan.f90 patch/cuRamses/godunov_fine.kjhan.f90)
sha256sum "${files[@]}" > donor_sources.sha256
git -C "$repo" diff --binary "$prior" "$rev" -- "${files[@]}" > experiment.patch
test -s experiment.patch
if [[ $mode == rescue ]]; then
    patch --batch --forward --fuzz=0 -p1 < experiment.patch > patch.log
else
    printf '%s\n' 'Unmodified donor sources; compile with the same flags as the rescue build.' > patch.log
fi
printf '%s\n' 'Isolated diagnostic CPU relink only. No simulation steps, snapshots, or backups. Reserve 4 GiB.' \
    "Available bytes=$free; donor=$donor; parent=$parent" > output_policy.txt
sha256sum job.sbatch revision.txt prior_revision.txt mode.txt donor_sources.sha256 experiment.patch patch.log \
    output_policy.txt patch/lagRamses/* patch/cuRamses/* "$mpi/mpi_mod.mod" \
    "$donor/artifacts.sha256" "$donor/reference_objects.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
mpiifx --version > compiler.txt
cmp compiler.txt "$donor/compiler.txt"
/home/kjhan/miniconda3/bin/python -B - "$donor" "$restore" "$objects" "$mpi" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex,subprocess,sys

donor,restore,objects,mpi=map(Path,sys.argv[1:])
commands=(objects.parent.parent/'make.log').read_text().splitlines()
template=shlex.split(next(line for line in commands if line.startswith('mpiifx ') and ' -c ../patch/lagRamses/poisson_commons.f90 ' in line))
flags=template[:template.index('-c')]
flags[flags.index('-I../patch/lagRamses')]='-Ipatch/lagRamses'
flags[1:1]=['-I.',f'-I{restore}',f'-I{mpi}',f'-I{objects}']
flags.extend(['-fp-model','precise'])
units=[('poisson_commons','patch/lagRamses/poisson_commons.f90'),
       ('qumond_composite_runtime','patch/lagRamses/qumond_composite_runtime.f90'),
       ('godunov_fine.kjhan','patch/cuRamses/godunov_fine.kjhan.f90'),
       ('output_amr.kjhan','patch/lagRamses/output_amr.kjhan.f90')]
for unit,path in units:
    cmd=flags+['-c',path,'-o',unit+'.o']
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
link=shlex.split(next(line for line in (donor/'build.log').read_text().splitlines()
                       if line.startswith('mpiifx ') and ' -o ramses_final3d ' in line))
replaced={unit+'.o' for unit,_ in units}
for i,arg in enumerate(link):
    if Path(arg).name in replaced:
        link[i]=Path(arg).name
        replaced.remove(Path(arg).name)
    elif arg.endswith('.o') and not Path(arg).is_absolute():
        link[i]=str(donor/arg)
if replaced:
    raise ValueError('Donor link misses replacement objects: '+repr(replaced))
print(shlex.join(link),flush=True)
subprocess.run(link,check=True)
PY
if [[ $mode == rescue ]]; then grep -aFq RAR_QUMOND_PRESSURE_RESCUE_V1 ramses_final3d; fi
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 compiler.txt build.log ramses_final3d poisson_commons.o qumond_composite_runtime.o \
    godunov_fine.kjhan.o output_amr.kjhan.o > artifacts.sha256
if [[ $mode == rescue ]]; then echo QUMOND_PRESSURE_RESCUE_BUILD_VERIFIED > COMPLETE; else echo QUMOND_PRESSURE_PRECISE_BASELINE_BUILD_VERIFIED > COMPLETE; fi
