#!/bin/bash
#SBATCH --job-name=rar-fdm-amr-temporal
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_temporal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_temporal_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
baseline=$base/runs/fdm_amr_interface_1765919
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_temporal.sbatch")
(cd "$baseline" && grep -Fxq FDM_AMR_INTERFACE_MEASURED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
binary=$(awk '$2 ~ /\/ramses_final3d$/ {print $2}' "$baseline/inputs.sha256")
[[ "$binary" == "$base/builds/bimond_rational_1765870/ramses_final3d" && -x "$binary" ]]
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_amr_temporal_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
cp -pR "$baseline"/{ic,ic_fine} .
ln -s "$baseline/hjm_subcycle" base_step

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
export RAR_FDM_CLOCK=1 RAR_FDM_HJM_SUBCYCLE=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

printf '%s\n' 'Fixed L6–L7 HJM–wave patch. Reuse the initial and final states from Grammar 1765919.' \
    'The half and quarter cap branches each write one final snapshot. noutput=1, aout=0.0101, tout=1.0d100.' \
    'Periodic output and backup intervals equal 1e9. Zero backups.' \
    'Measured baseline HDF5 size is 67571168 bytes. Expected new snapshot payload is 135142336 bytes total.' \
    'Each new HDF5 file is capped at 160 MiB. The launch requires 1 GiB of free space for snapshots, IC copies and diagnostics.' \
    "Free bytes before launch: $free." > output_policy.txt
names=(half_step quarter_step)
caps=(0.0015625 0.00078125)
for i in "${!names[@]}"; do
    name=${names[i]}
    cap=${caps[i]}
    mkdir "$name"
    sed -e "s/^ aexp_step_limit=0.003125$/ aexp_step_limit=$cap/" \
        -e 's/^ noutput=2$/ noutput=1/' \
        -e 's/^ aout=.*$/ aout=0.0101/' \
        -e 's/^ tout=.*$/ tout=1.0d100/' base_step/effective.nml > "$name/effective.nml"
    for key in "aexp_step_limit=$cap" 'noutput=1' 'aout=0.0101' 'tout=1.0d100' \
        'nstepmax=32' 'match_aout=.true.' 'foutput=1000000000' 'fbackup=1000000000' \
        'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'gpu_hydro=.false.' \
        'sink=.false.' 'metal=.false.' 'cooling=.false.' 't_star=0.0' 'eps_star=0.0' 'rt=.false.' \
        'use_fftw=.true.' 'abort_on_mg_nonconvergence=.true.' \
        'fdm_use_hjm=.true.' 'fdm_cn_tol=1.0d-13' 'fdm_first_wave_level=7' 'nsubcycle=2,1'; do
        grep -Fxq " $key" "$name/effective.nml"
    done
    printf 'effective=%s/%s/effective.nml\n' "$root" "$name" >> output_policy.txt
done
sha256sum "$binary" "$baseline/artifacts.sha256" job.sbatch revision.txt output_policy.txt \
    ic/ic_* ic_fine/ic_* tests/*.py provenance/tools/*.py {half_step,quarter_step}/effective.nml > inputs.sha256
cat output_policy.txt

for name in "${names[@]}"; do
    (
        cd "$name"
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        snapshots=(output_[0-9]*)
        backups=(backup_[0-9]*)
        test "${#snapshots[@]}" -eq 1
        test "${#backups[@]}" -eq 0
        test -f output_00001/COMPLETE
        test "$(stat -c %s output_00001/data_00001.h5)" -le "$((160*1024*1024))"
    )
done

"${py[@]}" provenance/tools/fdm_amr_interface.py "$root" 0.0101 --temporal > convergence.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 convergence.json {half_step,quarter_step}/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_TEMPORAL_MEASURED > COMPLETE
