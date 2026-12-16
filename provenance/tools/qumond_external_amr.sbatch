#!/bin/bash
#SBATCH --job-name=rar-q-external-amr
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_external_amr_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_external_amr_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pinned source revision}
tool=provenance/tools/qumond_external_amr
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
ref=$base/builds/qumond_g434_fft_1764118
test_job=${2:-1765834}
[[ "$test_job" =~ ^[1-9][0-9]*$ ]]
test=$base/builds/qumond_g434_fft_$test_job
(cd "$ref"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
(cd "$test"; grep -Fxq G434_MPI_FFT_EXTERNAL_RECENTER_RELINK_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
free=$(df -B1 --output=avail "$base/analysis" | tail -1)
test "$free" -gt 2147483648
out=$base/analysis/qumond_external_amr_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$ref/ramses_final3d" ramses_reference
cp "$test/ramses_final3d" ramses_test
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "available_bytes=$free" "diagnostic_budget_bytes=2147483648" "test_build_job=$test_job" \
    "run=initial z49 AMR publication, runner can take the first internal step" \
    "nstepmax=0 noutput=1 aout=1.1 tout=1e100 foutput=1000000000 fbackup=1000000000 snapshots=0" > output_policy.txt
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" prepare "$out" --template provenance/tools/qumond_directional_wave.nml.in
printf '%s\n' "$out"/*/*/effective.nml > effective_paths.txt
sha256sum revision.txt output_policy.txt effective_paths.txt job.sbatch ramses_* \
    "$tool.py" provenance/tools/qumond_directional_wave.{py,nml.in} \
    */ic*/ic_* */*/effective.nml "$ref/artifacts.sha256" "$test/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=.02
for d in {strong,weak,zero}/*_*/; do
    case "$d" in
        *_reference/) binary=ramses_reference; ranks=2 ;;
        *_test/) binary=ramses_test; ranks=2 ;;
        *_four/) binary=ramses_test; ranks=4 ;;
    esac
    (
        cd "$d"
        if srun --mpi=pmi2 --ntasks="$ranks" --cpu-bind=cores "$out/$binary" effective.nml > run.log 2>&1 &&
            grep -Fq 'Run completed' run.log &&
            ! grep -Ei 'failed to converge|FATAL:|ERROR:|NaN/Inf detected' run.log; then
            grep -Fq RAR_QUMOND_PUBLICATION_V1 run.log
        else
            grep -m1 'QUMOND composite publication failed:' run.log > REJECTED ||
                printf 'See run.log\n' > REJECTED
        fi
    )
done
test -z "$(find "$out" -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" analyze "$out"
sha256sum --strict --status -c inputs.sha256
shopt -s nullglob
sha256sum inputs.sha256 */*/run.log */*/REJECTED */*/composite_epoch_00000_rank*_leaf.tsv amr_comparison.json > artifacts.sha256
printf 'QUMOND_AMR_EXTERNAL_RECENTER_VERIFIED\n' > COMPLETE
