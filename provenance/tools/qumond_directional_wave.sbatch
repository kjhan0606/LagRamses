#!/bin/bash
#SBATCH --job-name=rar-q-directional
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_directional_wave_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_directional_wave_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pinned source revision}
amplitude=${2:-0.0001}
tool=provenance/tools/qumond_directional_wave
cmp "$0" <(git -C "$repo" show "$revision:$tool.sbatch")
build_job=${3:-1764118}
[[ "$build_job" =~ ^[1-9][0-9]*$ ]]
build=$base/builds/qumond_g434_fft_$build_job
marker=G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED
if [[ "$build_job" != 1764118 ]]; then
    marker=G434_MPI_FFT_EXTERNAL_RECENTER_RELINK_VERIFIED
fi
(cd "$build"; grep -Fxq "$marker" COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
free=$(df -B1 --output=avail "$base/analysis" | tail -1)
test "$free" -gt 2147483648
out=$base/analysis/qumond_directional_wave_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$build/ramses_final3d" ramses_final3d
cmp ramses_final3d "$build/ramses_final3d"
printf '%s\n' "$revision" > revision.txt
printf '%s\n' "available_bytes=$free" "diagnostic_budget_bytes=2147483648" \
    "run=initial z49 publication, runner can take the first internal step" "amplitude=$amplitude" "binary_build_job=$build_job" "noutput=1 aout=1.1 tout=1e100" \
    "nstepmax=0 foutput=1000000000 fbackup=1000000000 snapshots=0" > output_policy.txt
git -C "$repo" archive "$revision" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" prepare "$out" --template "$tool.nml.in" --amplitude "$amplitude"
printf '%s\n' "$out"/[56]_*/effective.nml > effective_paths.txt
sha256sum revision.txt output_policy.txt effective_paths.txt ramses_final3d job.sbatch \
    "$tool.py" "$tool.nml.in" ic*/ic_* [56]_*/effective.nml > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=.02
for d in [56]_*/; do
    (cd "$d"
     srun --mpi=pmi2 --ntasks=2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
     grep -Fq RAR_QUMOND_PUBLICATION_V1 run.log
     ! grep -Ei 'failed to converge|FATAL:|ERROR:|NaN/Inf detected' run.log)
done
test -z "$(find "$out" -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" analyze "$out"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 [56]_*/run.log [56]_*/composite_epoch_00000_rank*_leaf.tsv waves.json > artifacts.sha256
printf 'QUMOND_DIRECTIONAL_WAVE_VERIFIED\n' > COMPLETE
