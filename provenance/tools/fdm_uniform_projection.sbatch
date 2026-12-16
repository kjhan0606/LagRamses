#!/bin/bash
#SBATCH --job-name=rar-fdm-uniform-projection
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_uniform_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_uniform_projection_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
build_job=${2:?Pass the completed CPU build job}
[[ "$build_job" =~ ^[1-9][0-9]*$ ]]
build=$base/builds/bimond_rational_$build_job
uniform=$base/runs/fdm_amr_uniform_reference_1766179
composite=$base/runs/fdm_amr_composite_spatial_1766266
wave=$base/runs/fdm_amr_wave_1766056
input128=$base/runs/fdm_amr_temporal_1765993
input256=$base/runs/fdm_amr_spatial_1766018
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_uniform_projection.sbatch")
(cd "$build" && grep -Fxq BUILD_COMPLETE COMPLETE && sha256sum --strict --status -c payload.sha256)
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
binary=$build/ramses_final3d
for run in "$uniform" "$composite" "$wave" "$input128" "$input256"; do
    (cd "$run" && sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
grep -Fxq FDM_AMR_UNIFORM_REFERENCE_MEASURED "$uniform/COMPLETE"
grep -Fxq FDM_AMR_COMPOSITE_SPATIAL_MEASURED "$composite/COMPLETE"
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 536870912
root=$base/runs/fdm_uniform_projection_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_uniform_projection,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -

printf '%s\n' 'Uniform wave+gas reference at 128 and 256 cubed, projected by volume to 128 cubed.' \
    'noutput=2 at aout=0.009899999778717757,0.0101. Initial and final density-only events.' \
    'Expected 33554432 bytes per event for two real64 grids, or 134217728 bytes across all four events.' \
    'No full snapshots or backups. Periodic and backup counters are 1e9.' \
    "Free bytes before launch: $free." > output_policy.txt
for n in 128 256; do
    name=mesh$n
    mkdir "$name"
    level=7
    grids=360000
    src=$input128/ic_fine
    if (( n==256 )); then
        level=8
        grids=2900000
        src=$input256/mesh128/ic_fine
    fi
    ln -s "$src" "$name/ic"
    sed -e "s/^ levelmin=7$/ levelmin=$level/" -e "s/^ levelmax=7$/ levelmax=$level/" \
        -e "s/^ ngridtot=360000$/ ngridtot=$grids/" -e "s|^ initfile(1)='../ic_fine'$| initfile(1)='ic'|" \
        -e '/^ fdm_use_hjm=.false.$/a\ fdm_density_projection_level=7' \
        "$uniform/uniform/effective.nml" > "$name/effective.nml"
    for key in "levelmin=$level" "levelmax=$level" "ngridtot=$grids" "initfile(1)='ic'" \
        'aexp_step_limit=0.00078125' 'nsubcycle=1' 'fdm_density_projection_level=7' \
        'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'sink=.false.' 'rt=.false.' \
        'cooling=.false.' 'metal=.false.' 't_star=0.0' 'eps_star=0.0' 'fdm_use_hjm=.false.' \
        'noutput=2' 'aout=0.009899999778717757,0.0101' 'tout=1.0d100,1.0d100' \
        'foutput=1000000000' 'fbackup=1000000000'; do
        grep -Fxq " $key" "$name/effective.nml"
    done
    printf 'effective=%s/%s/effective.nml\n' "$root" "$name" >> output_policy.txt
done
cat output_policy.txt
sha256sum "$binary" "$build/payload.sha256" "$uniform/artifacts.sha256" "$composite/artifacts.sha256" \
    "$wave/artifacts.sha256" "$input128/inputs.sha256" "$input256/inputs.sha256" \
    job.sbatch revision.txt output_policy.txt {mesh128,mesh256}/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

for n in 128 256; do
    (
        cd "mesh$n"
        test -s ic/ic_deltab
        threads=1
        if (( n==256 )); then threads=4; fi
        OMP_NUM_THREADS=$threads srun --mpi=pmi2 --ntasks=1 --cpus-per-task="$threads" --cpu-bind=cores \
            "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        dumps=(output_[0-9]* backup_[0-9]*)
        test "${#dumps[@]}" -eq 0
        for id in 00001 00002; do
            test -s "fdm_density_$id.txt"
            test "$(stat -c %s "fdm_density_$id.bin")" -eq 33554432
        done
    )
done
"${py[@]}" provenance/tools/fdm_uniform_projection.py "$root" "$uniform" "$composite" "$wave" 0.0101 > resolution.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 resolution.json {mesh128,mesh256}/{run.log,fdm_density_*.bin,fdm_density_*.txt} > artifacts.sha256
echo FDM_UNIFORM_PROJECTION_MEASURED > COMPLETE
