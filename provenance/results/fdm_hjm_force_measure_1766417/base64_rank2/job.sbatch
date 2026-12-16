#!/bin/bash
#SBATCH --job-name=rar-fdm-hjm-force
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:40:00
#SBATCH --array=0-2
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_force_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_force_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the experiment revision}
tool=provenance/tools/fdm_hjm_force_convergence
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
reference=$base/runs/fdm_amr_composite_native_1766242
highres=$base/runs/fdm_amr_composite_spatial_1766266
build=$base/builds/bimond_rational_1766355
binary=$build/ramses_final3d
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
for run in "$reference" "$highres"; do
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
level=6
ranks=2
size=67571168
cap=160
source_run=$reference/composite_wave
case "$SLURM_ARRAY_TASK_ID" in
    0) ranks=1 ;;
    1) ;;
    2) level=7; size=539870192; cap=750; source_run=$highres/mesh128 ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 3221225472
root=$base/runs/fdm_hjm_force_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "Short HJM-wave force evolution. Base level $level with $ranks MPI ranks and two fine subcycles." \
    'Initial and final density measurements. noutput=2 at aout=0.009899999778717757,0.0101.' \
    "Two HDF5 dumps, estimated $size bytes each, $((2*size)) total, capped at $cap MiB per file." \
    "Zero backups. Three arms together estimate 1350025056 HDF5 bytes. Free bytes before launch: $free." \
    "effective=$root/effective.nml" > output_policy.txt
cat output_policy.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_interface_flux}.py \
    provenance/tools/{fdm_hjm_force_convergence,fdm_amr_interface,fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_timestep_convergence,fdm_uniform_projection,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
for folder in ic ic_fine; do
    mkdir "$folder"
    for file in "$source_run/$folder"/ic_*; do
        [[ ${file##*/} != ic_refmap ]] || continue
        ln -s "$file" "$folder/"
    done
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" "$tool.py" mask "$root" "$level"
sed -e 's/^ nsubcycle=1,1$/ nsubcycle=2,1/' \
    -e 's/^ fdm_use_hjm=.false.$/ fdm_use_hjm=.true./' \
    -e 's/^ fdm_hjm_qp=.false.$/ fdm_hjm_qp=.true./' \
    -e '/^ fdm_composite_kinetic=.true.$/d' \
    "$source_run/effective.nml" > effective.nml
sed -i -e 's/^ x_refine=.*/ x_refine=2*0.375/' -e 's/^ y_refine=.*/ y_refine=2*0.375/' \
    -e 's/^ z_refine=.*/ z_refine=2*0.375/' effective.nml
for key in "levelmin=$level" "levelmax=$((level+1))" "fdm_first_wave_level=$((level+1))" \
    'ic_refmap_fixed=.true.' 'nsubcycle=2,1' 'aexp_step_limit=0.00078125' 'nrestart=0' \
    'fdm_hjm_qp=.true.' 'fdm_use_hjm=.true.' 'fdm_cn_tol=1.0d-13' 'fdm_kinetic=1' \
    'noutput=2' 'aout=0.009899999778717757,0.0101' 'tout=1.0d100,1.0d100' \
    'match_aout=.true.' 'foutput=1000000000' 'fbackup=1000000000' \
    'cosmo=.true.' 'hydro=.true.' 'poisson=.true.' 'use_fdm=.true.' 'use_fftw=.true.' \
    'pic=.false.' 'sink=.false.' 'rt=.false.' 'use_mond=.false.' 'dust_mass_enabled=.false.' \
    'metal=.false.' 'cooling=.false.' 't_star=0.0' 'eps_star=0.0' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $key" effective.nml
done
sha256sum job.sbatch revision.txt effective.nml output_policy.txt tests/*.py provenance/tools/*.py \
    ic/ic_* ic_fine/ic_* "$binary" "$build/payload.sha256" \
    "$reference/artifacts.sha256" "$highres/artifacts.sha256" > inputs.sha256

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_DYNAMIC=FALSE RAR_FDM_CLOCK=1 RAR_FDM_HJM_SUBCYCLE=1 RAR_FDM_FLUX_AUDIT=1
srun --mpi=pmi2 --ntasks="$ranks" --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
for marker in 'Run completed' 'FFT direct solve DONE' 'qp on fluid=T' 'RAR_FDM_POISSON_BACKGROUND_V1'; do
    grep -Fq "$marker" run.log
done
if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
shopt -s nullglob
dumps=(output_[0-9]* backup_[0-9]*)
test "${#dumps[@]}" -eq 2
for id in 00001 00002; do
    test -f "output_$id/COMPLETE"
    test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((cap*1024*1024))"
done
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log output_*/{data_*.h5,dm_run_provenance_*.txt} > artifacts.sha256
printf '%s\n' FDM_HJM_FORCE_EVOLVED > COMPLETE
