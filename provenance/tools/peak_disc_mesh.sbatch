#!/bin/bash
#SBATCH --job-name=rar-disc-mesh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_mesh_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
build=$base/builds/peak_dual_birth_1781639
parent=$base/runs/qumond_cosmo_step_1747147
root=$base/runs/peak_disc_mesh_${SLURM_JOB_ID:?}
script=$(realpath "$0")
if [[ ${1:-} == stage ]]; then
    mkdir "$root"
    cd "$root"
    mkdir off on
    cp "$script" job.sbatch
    git -C "$repo" rev-parse HEAD > revision.txt
    cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_disc_mesh.sbatch")
    grep -Fxq cb20ef3f0a357f093a457d149805d0ee4ae6149a "$build/revision.txt"
    (cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --status -c inputs.sha256 artifacts.sha256)
    (cd "$parent";grep '  ic3/' inputs.sha256 |sha256sum --strict --status -c -)
    cp -r "$parent/ic3" .
    cp "$build/source/bin/ramses_final3d" .
    sed -e '/initfile([23])/d' -e 's/nstepmax=2/nstepmax=4/' -e 's/ic_refmap_fixed=.true./ic_refmap_fixed=.false./' \
        -e '/levelmax=5/a\ nlevel_collapse=2' -e '/ngridtot/i\ ngridmax_auto=.false.' -e 's/nexpand=5\*0/nexpand=5*1/' "$parent/qumond/effective.nml" > off/effective.nml
    sed '/^&REFINE_PARAMS/r /dev/stdin' off/effective.nml > on/effective.nml <<'END'
 rar_disc_level=5
 rar_disc_center=0.99,0.02,0.5
 rar_disc_normal=0.2857142857142857,0.42857142857142855,0.8571428571428571
 rar_disc_radius_kpc=45.
 rar_disc_halfheight_kpc=5.
 rar_disc_start_a=0.019
END
    sha256sum job.sbatch revision.txt ramses_final3d ic3/* */effective.nml > inputs.sha256
    exit
fi
cd "$root"
trap 'touch FAILED' ERR
cmp "$0" job.sbatch
for attempt in {1..240};do test ! -e AUDITED || break; sleep 1;done
grep -Fxq "$SLURM_JOB_ID" AUDITED
sha256sum --strict --status -c inputs.sha256
test "$(df -B1 --output=avail . | tail -1)" -gt 2147483648
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_EVOLVE_DT=0.002
for mode in off on;do
    (cd "$mode";test ! -e run.log;srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1)
    grep -q 'Run completed' "$mode/run.log"
    grep -q 'IC/namelist omega_b consistent' "$mode/run.log"
    if grep -Ei 'Too many iterations in solve_cooling|ERROR in solve_cooling|failed to converge|\bnan\b|infinity|negative density' "$mode/run.log";then exit 2;fi
    test -z "$(find "$mode" -name 'output_*' -o -name 'backup_*')"
done
sha256sum --strict --status -c inputs.sha256
sha256sum */run.log */composite_epoch_*_leaf.tsv > results.sha256
echo RUNS_FINISHED > COMPLETE
