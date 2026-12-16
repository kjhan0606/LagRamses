#!/bin/bash
#SBATCH --job-name=rar-g480-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_clock_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_clock.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
root=$base/analysis/g480_clock_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
ref=provenance/results/lcdm_g434_stellar_start_1752802
git -C "$repo" archive "$rev" provenance/tools/g480_clock.py "$ref"/{clock/header.bin,clock/elapsed.json,zoom/effective.nml,zoom/run.log.gz,zoom/audit.json} provenance/results/g480_thermal_1763116/zoom/effective.nml | tar -xf -
sha256sum "$ref"/{clock/header.bin,clock/elapsed.json,zoom/effective.nml,zoom/run.log.gz,zoom/audit.json} > parents.sha256
args=()
if [[ ${2:-} != test ]]; then
    test "$#" -eq 1
    run=$base/runs/g480_thermal_1763124
    grep -Fxq G480_THERMAL_COMPLETE "$run/COMPLETE"
    cmp "$run/zoom/effective.nml" provenance/results/g480_thermal_1763116/zoom/effective.nml
    (cd "$run"; sha256sum -c --status inputs.sha256 artifacts.sha256 parents.sha256)
    grep '  ics/level_008/ic_deltab$' "$run/zoom/selected_inputs.sha256" | cut -d' ' -f1 > field.hash
    echo "$(cat field.hash)  $run/zoom/ic8/ic_deltab" | sha256sum -c --status
    sha256sum "$run"/{artifacts,inputs}.sha256 >> parents.sha256
    args=("$run/zoom")
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EB provenance/tools/g480_clock.py "${args[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 clock.json > artifacts.sha256
if [[ ${2:-} == test ]]; then echo G480_CLOCK_CONTROL; else echo G480_CLOCK; fi > COMPLETE
