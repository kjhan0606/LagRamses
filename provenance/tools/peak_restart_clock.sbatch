#!/bin/bash
#SBATCH --job-name=rar-clock-unit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_restart_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_restart_clock_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_restart_clock.sbatch")
root=$base/analysis/peak_restart_clock_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_restart_clock.f90" >clock.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for id in 1791684 1791685;do
    b=$base/builds/peak_morton_$id
    (cd "$b"
     cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_energy_build_1791684/${id}_artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
    dir=$b/source/bin
    # Use the verified solver link order, replacing only the main program.
    read -ra flags < <(grep '^mpiifx .* ramses.o -o ramses_final3d ' "$b/make.log")
    objs=()
    for arg in "${flags[@]}";do
        [[ $arg != ramses.o ]] || break
        if [[ $arg =~ ^[a-zA-Z0-9_.-]+\.o$ ]];then objs+=("$dir/$arg");fi
    done
    test "${#objs[@]}" -gt 100
    mpiifx -qopenmp -check all -traceback -I"$dir" clock.f90 "${objs[@]}" -o "check$id" \
        -L/home/kjhan/local/hdf5/lib -lhdf5_fortran -lhdf5 -lz -L/home/kjhan/local/lib -lfftw3_mpi -lfftw3_omp -lfftw3 -lm
    srun --mpi=pmi2 --kill-on-bad-exit=1 "./check$id" >"$id.log"
    grep -Fq 'PASS initial state, first and later restored totals' "$id.log"
    sha256sum "$b/objects.sha256" "check$id" >>inputs.sha256
done
sha256sum job.sbatch revision.txt clock.f90 inputs.sha256 179168{4,5}.log >artifacts.sha256
echo RESTART_CLOCK_PASSED >COMPLETE
