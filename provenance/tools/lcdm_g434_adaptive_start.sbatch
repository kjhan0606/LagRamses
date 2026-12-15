#!/bin/bash
#SBATCH --job-name=rar-g434-start13
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_start13_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_start13_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
test "$#" = 3
revision=$1
[[ $2 =~ ^[0-9]+$ && $3 =~ ^[a-f0-9]{64}$ ]]
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
solver=9caad93707e30ecb12ce3e29449a0a46832f3b20
build=$base/builds/g434_birth_$2
ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/lcdm_g434_adaptive_start.sbatch")
grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE "$ic/COMPLETE"
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    echo "$3  PAYLOAD.sha256" | sha256sum -c --status
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
    grep -Fxq "source=$solver" revisions.txt
    test "$(git -C source rev-parse HEAD)" = "$solver"
    grep -Fxq phase=1 revisions.txt
    cmp phase.patch <(git -C "$repo" show "$revision:provenance/tools/g434_phase.patch")
    test "$(git -C source diff --name-only HEAD)" = patch/lagRamses/init_part.f90
)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 536870912000
root=$base/runs/g434_start13_$SLURM_JOB_ID
mkdir "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cd "$root"
cp "$0" job.sbatch
printf 'runner=%s\nsolver=%s\nbuild=%s\npayload=%s\n' "$revision" "$solver" "$build" "$3" > revisions.txt
archive=provenance/results/lcdm_g434_enclosing_z99_1746560
git -C "$repo" archive "$revision" \
  provenance/tools/lcdm_g434_{adaptive_start,startup_audit,phase_check,registration,mode_pairs,metal_layout,metal_pair,headers,reader_check,density_floor_summary,build_parity}.py \
  provenance/tools/lcdm_compare_start_density_floors.py \
  "$archive"/reader_1746923/{selected_inputs.sha256,reader_density_check.json,effective.nml} \
  "$archive"/measured/geometry_z99.json | tar -x
tools=$root/provenance/tools
echo "1da0fcbca1c362bd7c820d1eeea85b0025dc57a2065d5918da48fc1a56aa31f3  $archive/reader_1746923/selected_inputs.sha256" | sha256sum -c --status
echo "20214427860cfe7d6eedee6456185441fd76142d21a85b8bdbf38968eed883b4  $archive/measured/geometry_z99.json" | sha256sum -c --status
python3 -IB -c 'import sys,pathlib
sys.path.insert(0,sys.argv[1])
from lcdm_g434_phase_check import verify_patch
build=pathlib.Path(sys.argv[2])
verify_patch(build/"source",build/"phase.patch")' "$tools" "$build"
# Test the raw periodic field registration once, independently of MPI redistribution.
grep -E '  ics/level_008/ic_(deltab|posc[xyz]|vel[cb][xyz])$' \
    "$archive/reader_1746923/selected_inputs.sha256" > registration.sha256
test "$(wc -l < registration.sha256)" -eq 10
(cd "$ic" && sha256sum -c --status "$root/registration.sha256")
parent=$base/runs/lcdm_z0_parent_direct_1271100
test "$(realpath "$parent/ic")" = "$base/initial_conditions/dmo_parent_z49_n256_1269226/ics/level_008"
echo "0ef2082836a15fd890f6c3893cfb9780402eb3a7eebc6c45447703bd889b8494  $parent/ic_artifacts.sha256" | sha256sum -c --status
sed -n 's|  [.]/ics/level_008/\(ic_posc[xyz]\)$|  \1|p' "$parent/ic_artifacts.sha256" > dmo.sha256
test "$(wc -l < dmo.sha256)" -eq 3
(cd "$parent/ic" && sha256sum -c --status "$root/dmo.sha256")
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python3 -EB "$tools/lcdm_g434_registration.py" "$ic" \
    "$parent/ic" "$archive/measured/geometry_z99.json" > registration.json
(cd "$parent/ic" && sha256sum -c --status "$root/dmo.sha256")
(cd "$ic" && sha256sum -c --status "$root/registration.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
python3 -EB "$tools/lcdm_g434_build_parity.py" "$build" > build_check.json
cp "$build/ramses_final3d" .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256" | sha256sum -c --status
printf 'adiabatic initialization only, z=99, two serial cases\nnoutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000 nstepmax=0\nexpected dumps and backups=0 free_bytes=%s\n' "$free" > output_policy.txt
python3 -EB "$tools/lcdm_g434_startup_audit.py" prepare "$ic"
for mode in fixed adaptive; do
    cd "$root/$mode"
    cp "$root/$archive/measured/geometry_z99.json" .
    realpath effective.nml | tee -a "$root/output_policy.txt"
    python3 -EB "$tools/lcdm_g434_startup_audit.py" header "$ic"
    sha256sum effective.nml header.json selected_inputs.sha256 ../ramses_final3d > inputs.sha256
    srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
    sha256sum -c --status inputs.sha256
    python3 -EB "$tools/lcdm_g434_startup_audit.py" audit "$ic"
done
cd "$root"
sha256sum job.sbatch revisions.txt dmo.sha256 registration.sha256 registration.json output_policy.txt build_check.json {fixed,adaptive}/{inputs.sha256,run.log,audit.json} > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G434_STARTUP_COMPARE_COMPLETE > COMPLETE
