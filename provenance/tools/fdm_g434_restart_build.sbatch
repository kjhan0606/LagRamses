#!/bin/bash
#SBATCH --job-name=rar-fdm-restart-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_restart_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_restart_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
runner=provenance/tools/fdm_g434_restart_build.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 2147483648
root=$base/builds/fdm_g434_restart_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:patch/lagRamses/restore_hdf5.f90" > restore_hdf5.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mpiifx --version > compiler.txt
for arm in wave hjm; do
    if [[ $arm == wave ]]; then donor=$base/builds/bimond_rational_1766507; else donor=$base/builds/bimond_rational_1767608; fi
    (cd "$donor"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum -c --status payload.sha256)
    cmp compiler.txt "$donor/compiler.txt"
    mkdir "$arm"
    cp "$donor/revision.txt" "$arm/donor_revision.txt"
    printf '%s\n' "$donor" > "$arm/donor_path.txt"
    donor_rev=$(awk 'NR==1{print $2}' "$donor/revision.txt")
    cmp "$donor/source/patch/lagRamses/restore_hdf5.f90" <(git -C "$repo" show "$donor_rev:patch/lagRamses/restore_hdf5.f90")
    (cd "$arm"; /home/kjhan/miniconda3/bin/python -B - "$donor" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys

donor=Path(sys.argv[1]); binary_dir=donor/'source/bin'
commands=(donor/'make.log').read_text().splitlines()
compile=shlex.split(next(row for row in commands if row.startswith('mpiifx ') and '-c ../patch/lagRamses/restore_hdf5.f90' in row))
compile[compile.index('-I../patch/lagRamses')]='-I'+str(donor/'source/patch/lagRamses')
compile.insert(1,'-I'+str(binary_dir))
compile[compile.index('../patch/lagRamses/restore_hdf5.f90')]='../restore_hdf5.f90'
print(shlex.join(compile),flush=True)
subprocess.run(compile,check=True)
link=shlex.split(next(row for row in commands if row.startswith('mpiifx ') and ' -o ramses_final3d ' in row))
if link.count('restore_hdf5.o')!=1:
    raise ValueError('Missing original HDF5 restore object')
for index,arg in enumerate(link):
    if arg.endswith('.o') and arg!='restore_hdf5.o':
        link[index]=str(binary_dir/arg)
print(shlex.join(link),flush=True)
subprocess.run(link,check=True)
PY
    test -x ramses_final3d
    grep -aFq 'FDM state restored through HDF5 streaming path' ramses_final3d
    sha256sum ramses_final3d restore_hdf5.o build.log donor_path.txt donor_revision.txt "$donor/payload.sha256" > payload.sha256
    sha256sum -c --status payload.sha256
    echo FDM_RESTART_RELINK_VERIFIED > COMPLETE)
done
sha256sum revision.txt job.sbatch compiler.txt restore_hdf5.f90 {wave,hjm}/{COMPLETE,payload.sha256} > artifacts.sha256
echo FDM_RESTART_BUILD_PAIR_VERIFIED > COMPLETE
