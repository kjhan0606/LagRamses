#!/bin/bash
#SBATCH --job-name=rar-ddo52-field
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_fixed_field_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_fixed_field_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/disc_map_1602168
binary_revision=29b3889c3d95520f2a027f0f2f10bc41ee1ea1ac
binary_sha256=c59411b3cc0027204ed9faf82fa9932b5a5fb7870964757c0a9d02dbdb3cb2f5
revision=${1:?Pass the full commit with the run script and inputs}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_fixed_field.sbatch")
grep -Fxq BUILD_COMPLETE "$build/COMPLETE"
grep -Fxq "commit $binary_revision" "$build/revision.txt"
(cd "$build" && sha256sum -c --status payload.sha256)

root=$base/runs/ddo52_fixed_field_${SLURM_JOB_ID:?}
free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge "$((64*1024**3))"
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
mkdir "$root/revision"
git -C "$repo" archive "$revision" provenance/tools provenance/results/ddo52_disc_map_20261203 \
    provenance/results/ddo52_stellar_source_20261203/summary.json | tar -x -C "$root/revision"
printf '%s\n' "$revision" > "$root/analysis_revision.txt"
printf '%s\n' "$binary_revision" > "$root/binary_revision.txt"
cp "$build/ramses_final3d" "$root/"
printf '%s  %s\n' "$binary_sha256" "$root/ramses_final3d" | sha256sum -c --status
cp "$0" "$root/job.sbatch"
printf 'purpose=DDO52 noncosmological fixed-source field and radius predictions\nlevelmin=8 levelmax=8 cell_kpc=0.25\nnoutput=1 aout=1.1 tout=1.0d100 foutput=1 fbackup=1000000000 nstepmax=1\nstep_1_snapshots=4 scale_factor=1\ncomparable_bytes_per_file=3585642320 budget_bytes_each=%s budget_bytes_total=%s free_bytes=%s\n' \
    "$((6*1024**3))" "$((24*1024**3))" "$free_bytes" > "$root/output_policy.txt"
cat "$root/output_policy.txt"

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$root/matplotlib"
python=/home/kjhan/miniconda3/bin/python
script=$root/revision/provenance/tools/ddo52_fixed_field.py
env -u LD_LIBRARY_PATH "$python" "$script" stage "$root"
for weighting in natural robust; do
    pair=$root/$weighting
    cmp "$pair/newtonian/disc_map_code.dat" "$pair/qumond/disc_map_code.dat"
    cmp "$pair/newtonian/effective.nml" <(sed 's/^ use_mond=.true.$/ use_mond=.false./' "$pair/qumond/effective.nml")
    for model in newtonian qumond; do
        dir=$pair/$model
        printf '%s\n' "$dir/effective.nml" >> "$root/effective_namelist_paths.txt"
        (cd "$dir" && sha256sum effective.nml disc_map_code.dat > inputs.sha256)
        for setting in 'gravity_type=-6' 'use_fftw=.true.' 'levelmin=8' 'levelmax=8' \
            'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1' 'fbackup=1000000000'; do
            grep -Fxq " $setting" "$dir/effective.nml"
        done
    done
done
cat "$root/effective_namelist_paths.txt"
for weighting in natural robust; do
    for model in newtonian qumond; do
        dir=$root/$weighting/$model
        (
            cd "$dir"
            srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$root/ramses_final3d" effective.nml > run.log 2>&1
        )
        for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE'; do
            grep -Fq "$marker" "$dir/run.log"
        done
        if [[ "$model" == qumond ]]; then grep -Fq 'full QUMOND with phantom density' "$dir/run.log"; fi
        if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|NaN detected|GRID_(CAPACITY_FIXED|GROW)' "$dir/run.log"; then
            touch "$root/FAILED"
            exit 1
        fi
        test "$(find "$dir" -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq 1
        test -f "$dir/output_00001/COMPLETE"
        test "$(stat -c %s "$dir/output_00001/data_00001.h5")" -le "$((6*1024**3))"
        test "$(find "$dir" -maxdepth 1 -type d -name 'backup_[0-9]*' | wc -l)" -eq 0
        (cd "$dir" && sha256sum -c --status inputs.sha256)
    done
done
env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 "$python" "$script" analyze "$root"
cd "$root"
sha256sum predicted_rings.csv predicted_features.csv primary_azimuthal_sensitivity.csv halo_sensitivity.csv field_checks.json \
    ramses_final3d binary_revision.txt analysis_revision.txt output_policy.txt \
    {natural,robust}/{newtonian,qumond}/{run.log,inputs.sha256,output_00001/data_00001.h5} > results.sha256
printf 'FIELD_PREDICTIONS_COMPLETE\n' > COMPLETE
env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 "$python" "$root/revision/provenance/tools/ddo52_feature_score.py" \
    freeze "$root" "$root/.frozen_prediction.json.tmp"
mv -T "$root/.frozen_prediction.json.tmp" "$root/frozen_prediction.json"
sha256sum frozen_prediction.json > frozen_prediction.sha256
