#!/bin/bash
#SBATCH --job-name=rar-lcdm-birth-restart-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_birth_restart_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_birth_restart_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?patched revision}
prior_rev=${2:?revision before the restart patch}
runner=provenance/tools/lcdm_g434_birth_restart_build.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
donor=$base/builds/g434_sink_popiii_1767659
restart=$base/runs/rar_hilbert_restore_1763964
verified=$base/runs/qumond_mpi_stellar_1763434
objects=$base/builds/paired_fft_1760792/source/bin
parent=$base/runs/lcdm_g434_fullphysics_epoch_1767665
(cd "$donor"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256)
cmp "$donor/ramses_final3d" "$parent/ramses_final3d"
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
root=$base/builds/lcdm_g434_birth_restart_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$prior_rev" > prior_revision.txt
printf '%s\n' "$donor" > donor_path.txt
cp "$donor/revision.txt" donor_revision.txt
mkdir -p patch/lagRamses
cp "$objects/../patch/lagRamses/amr_parameters.jaehyun.f90" patch/lagRamses/
cp "$restart/patch/lagRamses/restore_hdf5.f90" patch/lagRamses/
cp "$restart/patch/lagRamses/amr_index.h" patch/lagRamses/
git -C "$repo" diff --binary "$prior_rev" "$rev" -- patch/lagRamses/amr_parameters.jaehyun.f90 patch/lagRamses/restore_hdf5.f90 > restart.patch
patch --batch --forward --fuzz=0 -p1 < restart.patch
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$donor/compiler.txt"
/home/kjhan/miniconda3/bin/python -B - "$donor" "$restart" "$verified" "$objects" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex,subprocess,sys

donor,restart,verified,objects=map(Path,sys.argv[1:])
commands=(objects.parent.parent/'make.log').read_text().splitlines()
units=('amr_parameters.jaehyun','restore_hdf5')
for unit in units:
    command=shlex.split(next(line for line in commands if line.startswith('mpiifx ') and line.endswith(' -o restore_hdf5.o')))
    command[-1]=unit+'.o'
    command[command.index('-I../patch/lagRamses')]='-Ipatch/lagRamses'
    command[1:1]=[f'-I{restart}',f'-I{verified}',f'-I{objects}']
    command[command.index('../patch/lagRamses/restore_hdf5.f90')]=f'patch/lagRamses/{unit}.f90'
    print(shlex.join(command),flush=True)
    subprocess.run(command,check=True)
link=shlex.split(next(row for row in (donor/'build.log').read_text().splitlines()
                     if row.startswith('mpiifx ') and ' -o ramses_final3d ' in row))
replacements={unit+'.o' for unit in units}
for index,arg in enumerate(link):
    name=Path(arg).name
    if name in replacements:
        link[index]=name
        replacements.remove(name)
    elif arg.endswith('.o') and not Path(arg).is_absolute():
        link[index]=str(donor/arg)
if replacements:
    raise ValueError('Missing donor objects: '+repr(replacements))
print(shlex.join(link),flush=True)
subprocess.run(link,check=True)
PY
grep -aFq RAR_BIRTH_TRACER_RESTORED_V1 ramses_final3d
sha256sum ramses_final3d {amr_parameters.jaehyun,restore_hdf5}.o compiler.txt build.log revision.txt prior_revision.txt donor_path.txt donor_revision.txt restart.patch patch/lagRamses/* "$donor/artifacts.sha256" > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo LCDM_BIRTH_RESTART_RELINK_VERIFIED > COMPLETE
