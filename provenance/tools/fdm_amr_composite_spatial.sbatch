#!/bin/bash
#SBATCH --job-name=rar-fdm-composite-spatial
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_composite_spatial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_composite_spatial_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
spatial=$base/runs/fdm_amr_spatial_1766018
middle=$base/runs/fdm_amr_composite_native_1766242
anchor=$base/runs/fdm_amr_uniform_reference_1766179
clocks=$base/runs/fdm_amr_wave_1766056/controls.json
build=$base/builds/bimond_rational_1766238
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_composite_spatial.sbatch")
(cd "$build" && grep -Fxq BUILD_COMPLETE COMPLETE && sha256sum --strict --status -c payload.sha256)
binary=$build/ramses_final3d
for run in "$spatial" "$middle" "$anchor"; do
    (cd "$run" && sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq FDM_AMR_SPATIAL_MEASURED "$spatial/COMPLETE"
grep -Fxq FDM_AMR_COMPOSITE_NATIVE_MEASURED "$middle/COMPLETE"
grep -Fxq FDM_AMR_UNIFORM_REFERENCE_MEASURED "$anchor/COMPLETE"
grep -Fq " $binary" "$middle/inputs.sha256"
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 3221225472
root=$base/runs/fdm_amr_composite_spatial_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_composite_spatial,fdm_amr_composite_native,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
ln -s "$middle/composite_wave" mesh64
printf '%s\n' 'Matched fixed-patch composite runs with base dimensions 32, 64 and 128. Reuse base 64.' \
    'Each fresh branch writes one initial and one final dump. noutput=2, aout=0.009899999778717757,0.0101.' \
    'The first threshold writes the initial state at a~0.01. Periodic and backup counters are 1e9.' \
    'Expected payload is two 8.5 MB and two 540 MB HDF5 files, about 1.10 GB total. No backups.' \
    'Caps are 32 MiB per base-32 file and 750 MiB per base-128 file.' \
    "Free bytes before launch: $free." > output_policy.txt
for n in 32 128; do
    name=mesh$n
    mkdir "$name"
    ln -s "$spatial/$name"/{ic,ic_fine} "$name/"
    sed -e 's/^ nsubcycle=2,1$/ nsubcycle=1,1/' \
        -e 's/^ fdm_use_hjm=.true.$/ fdm_use_hjm=.false.\n fdm_composite_kinetic=.true./' \
        "$spatial/$name/effective.nml" > "$name/effective.nml"
    first=5
    if (( n==128 )); then first=7; fi
    for key in "levelmin=$first" "levelmax=$((first+1))" 'nsubcycle=1,1' 'fdm_use_hjm=.false.' \
        'fdm_composite_kinetic=.true.' 'ic_refmap_fixed=.true.' 'aexp_step_limit=0.00078125' \
        'noutput=2' 'aout=0.009899999778717757,0.0101' 'tout=1.0d100,1.0d100' \
        'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.' \
        'hydro=.true.' 'poisson=.true.' 'pic=.false.' 'sink=.false.' 'rt=.false.' \
        'metal=.false.' 'cooling=.false.' 't_star=0.0' 'eps_star=0.0'; do
        grep -Fxq " $key" "$name/effective.nml"
    done
    printf 'effective=%s/%s/effective.nml\n' "$root" "$name" >> output_policy.txt
done
cat output_policy.txt

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

sha256sum "$binary" "$build/payload.sha256" "$spatial/artifacts.sha256" "$middle/artifacts.sha256" \
    "$anchor/artifacts.sha256" "$clocks" job.sbatch revision.txt output_policy.txt \
    {mesh32,mesh128}/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256
for n in 32 128; do
    (
        cd "mesh$n"
        test -s ic/ic_deltab
        test -s ic_fine/ic_deltab
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        grep -Fq 'RAR_FDM_COMPOSITE_STEP_V1' run.log
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        snapshots=(output_[0-9]*)
        backups=(backup_[0-9]*)
        test "${#snapshots[@]}" -eq 2
        test "${#backups[@]}" -eq 0
        cap=32
        if (( n==128 )); then cap=750; fi
        for id in 00001 00002; do
            test -f "output_$id/COMPLETE"
            test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((cap*1024*1024))"
        done
    )
done
"${py[@]}" provenance/tools/fdm_amr_composite_spatial.py "$root" "$spatial" "$anchor" "$clocks" 0.0101 > convergence.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 convergence.json {mesh32,mesh128}/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_COMPOSITE_SPATIAL_MEASURED > COMPLETE
