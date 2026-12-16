#!/bin/bash
#SBATCH --job-name=rar-fdm-wave-control
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_wave_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_wave_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
spatial=$base/runs/fdm_amr_spatial_1766018
temporal=$base/runs/fdm_amr_temporal_1765993
reference=$base/runs/fdm_amr_interface_1765919
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_wave_controls.sbatch")
for run in "$spatial" "$temporal" "$reference"; do
    (cd "$run" && sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq FDM_AMR_SPATIAL_MEASURED "$spatial/COMPLETE"
binary=$(awk '$2 ~ /\/ramses_final3d$/ {print $2}' "$spatial/inputs.sha256")
[[ "$binary" == "$base/builds/bimond_rational_1765870/ramses_final3d" && -x "$binary" ]]
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 3221225472
root=$base/runs/fdm_amr_wave_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
ln -s "$temporal/quarter_step" hjm_sub64
ln -s "$reference/hjm_subcycle" hjm_initial64
ln -s "$spatial/mesh128" hjm_sub128

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
export RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

printf '%s\n' 'Synchronous all-wave controls at base 64 and 128 and a synchronous HJM control at base 64.' \
    'The HJM controls keep coarse-level quantum pressure disabled, as in the existing subcycled baseline.' \
    'Each fresh branch writes an initial and a final dump. noutput=2, aout=0.009899999778717757,0.0101.' \
    'The first threshold writes the initial state at a~0.01. Periodic output and backup counters are 1e9.' \
    'Estimated HDF5 payload is 4 x 67.6 MB plus 2 x 540 MB, about 1.35 GB total. No backups.' \
    'The caps are 160 MiB per base-64 dump and 750 MiB per base-128 dump. Required free space is 3 GiB.' \
    "Free bytes before launch: $free." > output_policy.txt
for name in wave64 wave128 hjm_sync64; do
    mkdir "$name"
    source=$temporal/quarter_step/effective.nml
    ic_root=$temporal
    first=6
    last=7
    if [[ "$name" == wave128 ]]; then
        ic_root=$spatial/mesh128
        source=$ic_root/effective.nml
        first=7
        last=8
    fi
    hjm=.false.
    if [[ "$name" == hjm_sync64 ]]; then hjm=.true.; fi
    ln -s "$ic_root"/{ic,ic_fine} "$name/"
    sed -e "s|^ initfile(1)=.*| initfile(1)='ic'|" \
        -e "s|^ initfile(2)=.*| initfile(2)='ic_fine'|" \
        -e 's/^ nsubcycle=2,1$/ nsubcycle=1,1/' \
        -e 's/^ noutput=.*$/ noutput=2/' \
        -e 's/^ aout=.*$/ aout=0.009899999778717757,0.0101/' \
        -e 's/^ tout=.*$/ tout=1.0d100,1.0d100/' \
        -e "s/^ fdm_use_hjm=.true.$/ fdm_use_hjm=$hjm\n fdm_hjm_qp=.false./" \
        "$source" > "$name/effective.nml"
    for key in "levelmin=$first" "levelmax=$last" "fdm_use_hjm=$hjm" 'fdm_hjm_qp=.false.' \
        'fdm_kinetic=1' 'fdm_cn_tol=1.0d-13' 'nsubcycle=1,1' 'aexp_step_limit=0.00078125' \
        'noutput=2' 'match_aout=.true.' 'aout=0.009899999778717757,0.0101' \
        'tout=1.0d100,1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
        "initfile(1)='ic'" "initfile(2)='ic_fine'" 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' \
        'poisson=.true.' 'use_fftw=.true.' 'ic_refmap_fixed=.true.' 'abort_on_mg_nonconvergence=.true.' \
        'sink=.false.' 'rt=.false.' 'cooling=.false.' 'metal=.false.' 't_star=0.0' 'eps_star=0.0'; do
        grep -Fxq " $key" "$name/effective.nml"
    done
    printf 'effective=%s/%s/effective.nml\n' "$root" "$name" >> output_policy.txt
done
sha256sum "$binary" "$spatial/artifacts.sha256" "$temporal/artifacts.sha256" "$reference/artifacts.sha256" \
    job.sbatch revision.txt output_policy.txt {wave64,wave128,hjm_sync64}/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256
cat output_policy.txt
for name in wave64 hjm_sync64 wave128; do
    (
        cd "$name"
        test -s ic/ic_deltab
        test -s ic_fine/ic_deltab
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        snapshots=(output_[0-9]*)
        backups=(backup_[0-9]*)
        test "${#snapshots[@]}" -eq 2
        test "${#backups[@]}" -eq 0
        cap=160
        if [[ "$name" == wave128 ]]; then cap=750; fi
        for id in 00001 00002; do
            test -f "output_$id/COMPLETE"
            test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((cap*1024*1024))"
        done
    )
done
"${py[@]}" provenance/tools/fdm_amr_interface.py "$root" 0.0101 --wave-controls > controls.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 controls.json {wave64,wave128,hjm_sync64}/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_WAVE_CONTROLS_MEASURED > COMPLETE
