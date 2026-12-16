#!/bin/bash
#SBATCH --job-name=rar-fdm-uniform-reference
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_uniform_reference_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_uniform_reference_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
patch=$base/runs/fdm_amr_uniform_transfer_1766164
controls=$base/runs/fdm_amr_wave_1766056
reference=$base/runs/fdm_amr_interface_1765919
ic_root=$base/runs/fdm_amr_temporal_1765993
build=$base/builds/bimond_rational_1766160
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_uniform_reference.sbatch")
(cd "$build" && grep -Fxq BUILD_COMPLETE COMPLETE && sha256sum --strict --status -c payload.sha256)
binary=$build/ramses_final3d
for run in "$patch" "$controls" "$reference" "$ic_root"; do
    (cd "$run" && sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq FDM_AMR_UNIFORM_TRANSFER_MEASURED "$patch/COMPLETE"
grep -Fxq FDM_AMR_WAVE_CONTROLS_MEASURED "$controls/COMPLETE"
grep -Fq " $binary" "$patch/inputs.sha256"
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 2147483648
root=$base/runs/fdm_amr_uniform_reference_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_uniform_reference,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -

ln -s "$patch"/{native_wave,uniform_wave} .
ln -s "$controls"/{controls.json,wave128} .
ln -s "$controls/hjm_sync64" hjm_wave
ln -s "$ic_root/ic_fine" .
mkdir uniform
sed 's/^ aexp_step_limit=0.003125$/ aexp_step_limit=0.00078125/' \
    "$reference/uniform/effective.nml" > uniform/effective.nml
for key in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'use_fftw=.true.' 'use_fdm=.true.' \
    'sink=.false.' 'rt=.false.' 'cooling=.false.' 'metal=.false.' 't_star=0.0' 'eps_star=0.0' \
    'fdm_use_hjm=.false.' 'fdm_split_order=2' 'nsubcycle=1' 'aexp_step_limit=0.00078125' \
    'levelmin=7' 'levelmax=7' "initfile(1)='../ic_fine'" 'noutput=2' 'match_aout=.true.' \
    'aout=0.009899999778717757,0.0101' 'tout=1.0d100,1.0d100' 'foutput=1000000000' 'fbackup=1000000000'; do
    grep -Fxq " $key" uniform/effective.nml
done
printf '%s\n' 'Uniform 128-cubed wave and gas reference with the archived small expansion-step cap.' \
    'One initial and one final dump with noutput=2 and aout=0.009899999778717757,0.0101.' \
    'The first threshold triggers the initial state at a~0.01. Periodic and backup counters are 1e9.' \
    'Expected payload is two HDF5 dumps of 486641120 bytes each. Cap is 672 MiB per dump. No backups.' \
    "Free bytes before launch: $free." "effective=$root/uniform/effective.nml" > output_policy.txt
cat output_policy.txt

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

sha256sum "$binary" "$build/payload.sha256" "$patch/artifacts.sha256" "$controls"/{artifacts.sha256,controls.json} \
    "$reference/artifacts.sha256" "$ic_root/inputs.sha256" job.sbatch revision.txt output_policy.txt \
    uniform/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256
(
    cd uniform
    test -s ../ic_fine/ic_deltab
    srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
    grep -Fq 'Run completed' run.log
    grep -Fq 'FFT direct solve DONE' run.log
    if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
    shopt -s nullglob
    snapshots=(output_[0-9]*)
    backups=(backup_[0-9]*)
    test "${#snapshots[@]}" -eq 2
    test "${#backups[@]}" -eq 0
    for id in 00001 00002; do
        test -f "output_$id/COMPLETE"
        test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((672*1024*1024))"
    done
)
"${py[@]}" provenance/tools/fdm_amr_uniform_reference.py "$root" 0.0101 > reference.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 reference.json uniform/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_UNIFORM_REFERENCE_MEASURED > COMPLETE
