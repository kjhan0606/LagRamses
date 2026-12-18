#!/bin/bash
#SBATCH --job-name=rar-cloud-mpi
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_mpi_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_mpi_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
donor=$base/builds/peak_dual_birth_1776581
out=$base/analysis/peak_cloud_mpi_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cloud_mpi.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
(cd "$donor";sha256sum --status -c artifacts.sha256 objects.sha256)
cmp "$donor/epoch0.log" <(git -C "$repo" show "$1:provenance/results/peak_dual_birth_1776581/epoch0.log")
mpiifx --version > compiler.txt;cmp compiler.txt "$donor/compiler.txt"
git -C "$repo" diff --name-only "$(cat "$donor/revision.txt")" "$1" -- amr hydro patch bin pm poisson > changed.txt
if grep -Ev '^patch/lagRamses/(flag_utils.kjhan|qumond_composite(_clouds|_particles|_sinks|_runtime)?)\.f90$' changed.txt;then exit 2;fi
git -C "$repo" archive "$1" patch/lagRamses/{amr_index.h,flag_utils.kjhan.f90,qumond_composite{,_clouds,_particles,_sinks,_runtime}.f90} tests/{test_cloud_parent_mpi,test_qumond_fixed_epoch}.f90 | tar xf -
sha256sum patch/lagRamses/* tests/* "$donor"/{epoch0.log,objects.sha256} > inputs.sha256
mkdir bin;cd bin
cp "$donor"/source/bin/*.{o,mod} .
/home/kjhan/miniconda3/bin/python -IsB - "$donor" <<'PY' > ../compile.log 2>&1
from pathlib import Path
import shlex, subprocess, sys
log = Path(sys.argv[1],"epoch0.log").read_text().splitlines()
cc,link=[shlex.split(s) for s in log if s.startswith("mpiifx ") and "test_qumond_fixed_epoch.o" in s]
def run(args):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
for unit in ["qumond_composite","qumond_composite_clouds","qumond_composite_particles","qumond_composite_sinks",
             "qumond_composite_runtime","flag_utils.kjhan","test_cloud_parent_mpi","test_qumond_fixed_epoch"]:
    folder="tests" if unit.startswith("test_") else "patch/lagRamses"
    run(cc[:cc.index("-c")]+["-check","bounds","-c",f"../{folder}/{unit}.f90","-o",unit+".o"])
run(link)
run([arg.replace("test_qumond_fixed_epoch","test_cloud_parent_mpi") for arg in link])
PY
srun --mpi=pmi2 -n2 ./test_cloud_parent_mpi > ../mpi.log
grep -Fq 'PASS remote cloud parent and ghost flags' ../mpi.log
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=0
export RAR_QUMOND_STELLAR_SOURCES=0 RAR_QUMOND_SINK_SOURCES=0 RAR_QUMOND_COMPOSITE_EXPORT=0 RAR_QUMOND_COMPOSITE_CONTINUUM=0
./test_qumond_fixed_epoch > ../fixed.log
cd ..
test "$(grep -c 'PASS cloud parent protection' fixed.log)" = 2
grep -q '^PASS three-level frozen publication' fixed.log
sha256sum --status -c inputs.sha256
sha256sum *.txt *.log inputs.sha256 job.sbatch > artifacts.sha256
echo CLOUD_MPI_VERIFIED > COMPLETE
