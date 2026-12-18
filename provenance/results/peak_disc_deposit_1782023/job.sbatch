#!/bin/bash
#SBATCH --job-name=rar-disc-deposit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_deposit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_deposit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
parent=$base/runs/peak_disc_load_1781918
smooth=$base/runs/peak_disc_smooth_1781972
build=$base/builds/peak_dual_birth_1781639
root=$base/runs/peak_disc_deposit_${SLURM_JOB_ID:?}
script=$(realpath "$0")
if [[ ${1:-} == stage ]];then
    mkdir "$root"
    cd "$root"
    cp "$script" job.sbatch
    git -C "$repo" rev-parse HEAD > revision.txt
    for name in peak_disc_load peak_disc_deposit;do git -C "$repo" show "$(cat revision.txt):provenance/tools/$name.py" > "$name.py";done
    cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_disc_deposit.sbatch")
    for d in "$parent" "$smooth";do (cd "$d";grep -Fxq RUNS_FINISHED COMPLETE;sha256sum --strict --status -c inputs.sha256 build.sha256 results.sha256);done
    mkdir live
    cp -r "$parent/ic3" .
    ln -s "$parent/128/load.bin" live/load.bin
    cp "$parent/128/effective.nml" live/
    cp "$smooth/ramses_final3d" fixed_source
    for mode in native restricted;do
        mkdir -p "$mode/run"
        cp -r "$smooth/ic3" "$mode/"
        cp "$smooth/disc/effective.nml" "$mode/run/"
    done
    sha256sum job.sbatch revision.txt *.py fixed_source live/{effective.nml,load.bin} */run/effective.nml ic3/* */ic3/* > inputs.sha256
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
for f in lagRamses/init_part.f90 cuRamses/force_fine.kjhan.f90;do
    cmp "$build/source/patch/$f" <(git -C "$repo" show "$(cat "$build/revision.txt"):patch/$f")
done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -E -s -c 'from peak_disc_load import build, Path, sys;build(Path(sys.argv[1]),include_parents=True)' "$build" > build.log 2>&1
run_probe(){
    (cd "$1";srun --mpi=pmi2 --cpu-bind=cores "$2" effective.nml > run.log 2>&1)
    for tag in 'Run completed' 'IC/namelist omega_b consistent' 'FFT direct solve DONE' 'FFTW3 CPU direct Poisson solver enabled';do grep -q "$tag" "$1/run.log";done
    if grep -Ei 'failed to converge|\bnan\b|infinity|negative density' "$1/run.log";then exit 2;fi
    test -z "$(find "$1" -name 'output_*' -o -name 'backup_*')"
}
run_probe live "$root/ramses_final3d"
"$py" -I peak_disc_deposit.py prepare "$parent" > source.txt
for mode in native restricted;do run_probe "$mode/run" "$root/fixed_source";done
"$py" -I peak_disc_deposit.py analyse "$parent" > comparison.txt
sha256sum --strict --status -c inputs.sha256
sha256sum *.f90 ramses_final3d */delta*.bin live/leaf.txt */run/leaf.txt > diagnostics.sha256
sha256sum job.sbatch revision.txt inputs.sha256 diagnostics.sha256 live/{effective.nml,run.log} */run/{effective.nml,run.log} comparison.txt source.txt > artifacts.sha256
echo PASS > COMPLETE
