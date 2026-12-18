#!/bin/bash
#SBATCH --job-name=rar-disc-smooth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_smooth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_smooth_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
parent=$base/runs/peak_disc_cdm_1781801
build=$base/builds/peak_dual_birth_1781639
root=$base/runs/peak_disc_smooth_${SLURM_JOB_ID:?}
script=$(realpath "$0")
if [[ ${1:-} == stage ]];then
    mkdir "$root"
    cd "$root"
    cp "$script" job.sbatch
    git -C "$repo" rev-parse HEAD > revision.txt
    git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_disc_smooth.py" > smooth.py
    git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_disc_load.py" > peak_disc_load.py
    cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_disc_smooth.sbatch")
    (cd "$parent";grep -Fxq RUNS_FINISHED COMPLETE;sha256sum --strict --status -c inputs.sha256 ic.sha256)
    cp -r "$parent/ic3" .
    for n in disc full;do
        mkdir "$n"
        sed -e 's/foutput=3/foutput=1000000000/' "$parent/on/effective.nml" > "$n/effective.nml"
    done
    sed -i 's/rar_disc_radius_kpc=45./rar_disc_radius_kpc=500./;s/rar_disc_halfheight_kpc=5./rar_disc_halfheight_kpc=500./' full/effective.nml
    sha256sum job.sbatch revision.txt smooth.py peak_disc_load.py */effective.nml ic3/* > inputs.sha256
    exit
fi
cd "$root"
trap 'touch FAILED' ERR
cmp "$0" job.sbatch
for attempt in {1..300};do test ! -e AUDITED || break; sleep 1;done
grep -Fxq "$SLURM_JOB_ID" AUDITED
sha256sum --strict --status -c inputs.sha256
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c objects.sha256 artifacts.sha256)
for f in lagRamses/amr_step.jaehyun.f90 cuRamses/force_fine.kjhan.f90;do
    cmp "$build/source/patch/$f" <(git -C "$repo" show "$(cat "$build/revision.txt"):patch/$f")
done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -E -s smooth.py "$build" > build.log 2>&1
sha256sum *.f90 ramses_final3d delta*.bin exact*.npz > build.sha256
for n in disc full;do
    (cd "$n";srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1)
    grep -q 'Run completed' "$n/run.log"
    grep -q 'IC/namelist omega_b consistent' "$n/run.log"
    grep -q 'FFT direct solve DONE' "$n/run.log"
    grep -q 'FFTW3 CPU direct Poisson solver enabled' "$n/run.log"
    if grep -Ei 'failed to converge|\bnan\b|infinity|negative density' "$n/run.log";then exit 2;fi
    test -z "$(find "$n" -name 'output_*' -o -name 'backup_*')"
done
sha256sum --strict --status -c inputs.sha256 build.sha256
sha256sum */run.log */leaf.txt > results.sha256
echo RUNS_FINISHED > COMPLETE
