#!/bin/bash
#SBATCH --job-name=rar-jeans-step
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/jeans_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/jeans_step_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 3 && $1 =~ ^[a-f0-9]{40}$ && $2 =~ ^[1-9][0-9]*$ && $3 =~ ^[a-f0-9]{64}$ ]]
rev=$1
build=$base/builds/g434_jeans_$2
variants=(legacy proper)
options=()
if [[ -f $build/thermal.patch ]]; then
    variants=(proper thermal)
    options=(--thermal)
    cmp "$build/thermal.patch" <(git -C "$repo" show "$rev:provenance/tools/g434_jeans_thermal.patch")
    grep -Eq '^[a-f0-9]{64}  thermal.patch$' "$build/inputs.sha256"
    grep -Eq '^[a-f0-9]{64}  thermal/PAYLOAD.sha256$' "$build/comparison.sha256"
fi
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_g434_jeans_step.sbatch")
(
    cd "$build"
    grep -Fxq G434_JEANS_PAIR_BUILT COMPLETE
    echo "$3  comparison.sha256" | sha256sum -c --status
    sha256sum -c --status comparison.sha256
    sha256sum -c --status inputs.sha256
    grep -Fxq 'source=9caad93707e30ecb12ce3e29449a0a46832f3b20' revisions.txt
    for case in "${variants[@]}"; do (cd "$case"; sha256sum -c --status PAYLOAD.sha256); done
)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/g434_jeans_step_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'if [[ ! -f COMPLETE ]]; then touch FAILED; fi' EXIT
cp "$0" job.sbatch
printf 'runner=%s\nbuild=%s\ncomparison_sha256=%s\n' "$@" > revisions.txt
for name in lcdm_g434_jeans_step lcdm_g434_density_floor_summary; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
archive=provenance/results/qumond_cosmo_cooling_1607453
git -C "$repo" archive "$rev" "$archive/inputs.sha256" "$archive/newtonian/effective.nml" | tar -xf -
python3 -B lcdm_g434_jeans_step.py prepare "$archive" "$base/runs/qumond_cosmo_step_1607453" "${options[@]}"
cmp "${variants[0]}/effective.nml" "${variants[1]}/effective.nml"
printf '%s\n' 'z49 periodic gas only, ordinary Newtonian AMR levels 3-5, nstepmax=2 courant_factor=0.004' \
    'cooling and UV on, J=4 test, stars, metals, AGN, dust, RT and PIC off' \
    'noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000' \
    'no scheduled outputs, zero expected snapshots/backups, 0 bytes, 1 GiB reserve' \
    "free_bytes=$free" > output_policy.txt
for case in "${variants[@]}"; do
    echo "$root/$case/effective.nml" >> output_policy.txt
    cp "$build/$case/ramses_final3d" "$case/"
    grep '  ramses_final3d$' "$build/$case/PAYLOAD.sha256" | (cd "$case"; sha256sum -c --status)
done
cat output_policy.txt
sha256sum *.py job.sbatch revisions.txt output_policy.txt ic*/ic_* */effective.nml */ramses_final3d > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@}; do unset "$key"; done
export RAR_JEANS_LEDGER=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
for case in "${variants[@]}"; do
    sha256sum -c --status inputs.sha256
    (cd "$case"; srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1)
    if compgen -G "$case/output_*" >/dev/null || compgen -G "$case/backup_*" >/dev/null; then exit 1; fi
    if grep -F 'Too many iterations in solve_cooling' "$case/run.log" >&2; then exit 1; fi
    grep -Fq 'Run completed' "$case/run.log"
    if grep -Eiq 'failed to converge|NaN/Inf detected|FATAL:|ERROR:' "$case/run.log"; then exit 1; fi
done
sha256sum -c --status inputs.sha256
env -u LD_LIBRARY_PATH python3 -B lcdm_g434_jeans_step.py check "${options[@]}" > summary.json
sha256sum inputs.sha256 */run.log summary.json > results.sha256
sha256sum -c --status results.sha256
echo JEANS_STEP_COMPLETE > COMPLETE
