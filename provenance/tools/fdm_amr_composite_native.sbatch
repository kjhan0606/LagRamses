#!/bin/bash
#SBATCH --job-name=rar-fdm-composite-native
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_composite_native_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_composite_native_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the diagnostic revision}
build_job=${2:?Pass the completed build job}
[[ "$build_job" =~ ^[1-9][0-9]*$ ]]
build=$base/builds/bimond_rational_$build_job
reference=$base/runs/fdm_amr_wave_1766056
ic_root=$base/runs/fdm_amr_temporal_1765993
anchor=$base/runs/fdm_amr_uniform_reference_1766179
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_composite_native.sbatch")
(cd "$build" && grep -Fxq BUILD_COMPLETE COMPLETE && sha256sum --strict --status -c payload.sha256)
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
binary=$build/ramses_final3d
(cd "$reference" && grep -Fxq FDM_AMR_WAVE_CONTROLS_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$ic_root" && sha256sum --strict --status -c inputs.sha256)
(cd "$anchor" && grep -Fxq FDM_AMR_UNIFORM_REFERENCE_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_amr_composite_native_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_composite_native,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -

printf '%s\n' 'Same-binary synchronous fixed two-level all-wave and composite gravity-gas runs.' \
    'Each branch writes two snapshots with noutput=2 and aout=0.009899999778717757,0.0101.' \
    'The first threshold writes the initial state at a~0.01. Periodic and backup counters are 1e9.' \
    'Four HDF5 files at about 67571168 bytes each. Cap is 160 MiB per file. No backups.' \
    "Free bytes before launch: $free." > output_policy.txt
for name in native_wave composite_wave; do
    mkdir "$name"
    ln -s "$ic_root"/{ic,ic_fine} "$name/"
    composite=.false.
    if [[ "$name" == composite_wave ]]; then composite=.true.; fi
    sed "/^ fdm_hjm_qp=.false.$/a\ fdm_composite_kinetic=$composite" \
        "$reference/wave64/effective.nml" > "$name/effective.nml"
    grep -Fxq " fdm_composite_kinetic=$composite" "$name/effective.nml"
    diff -u "$reference/wave64/effective.nml" <(sed '/^ fdm_composite_kinetic=/d' "$name/effective.nml")
    printf 'effective=%s/%s/effective.nml\n' "$root" "$name" >> output_policy.txt
done
cat output_policy.txt
sha256sum "$build/payload.sha256" "$binary" "$reference"/{artifacts.sha256,controls.json} "$ic_root/inputs.sha256" "$anchor/artifacts.sha256" \
    job.sbatch revision.txt output_policy.txt {native_wave,composite_wave}/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
export RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

for name in native_wave composite_wave; do
    (
        cd "$name"
        test -s ic/ic_deltab
        test -s ic_fine/ic_deltab
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if [[ "$name" == composite_wave ]]; then grep -Fq 'RAR_FDM_COMPOSITE_STEP_V1' run.log; fi
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        snapshots=(output_[0-9]*)
        backups=(backup_[0-9]*)
        test "${#snapshots[@]}" -eq 2
        test "${#backups[@]}" -eq 0
        for id in 00001 00002; do
            test -f "output_$id/COMPLETE"
            test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((160*1024*1024))"
        done
    )
done
"${py[@]}" provenance/tools/fdm_amr_composite_native.py "$root" "$reference" "$anchor" 0.0101 > composite.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 composite.json {native_wave,composite_wave}/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_COMPOSITE_NATIVE_MEASURED > COMPLETE
