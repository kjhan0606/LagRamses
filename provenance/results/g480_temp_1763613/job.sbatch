#!/bin/bash
#SBATCH --job-name=rar-g480-temp
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_temp_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_temp_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
tools=provenance/tools/g480_temp
cmp "$0" <(git -C "$repo" show "$rev:$tools.sbatch")
out=$base/analysis/g480_temp_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ref=provenance/results
ref=$ref/g480_pfix_run_1763411
git -C "$repo" archive "$rev" "$tools.py" "$ref"/{inputs.sha256,artifacts.sha256,zoom/{audit.json,effective.nml,pressure.csv,selected_inputs.sha256}} | tar -xf -
(cd "$ref"; sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256)
initial=$base/initial_conditions/g480_reaudit_1762967
(cd "$initial"; grep '  ics/level_008/ic_deltab$' "$out/$ref/zoom/selected_inputs.sha256"|sha256sum -c -)
head -c 56 "$initial/ics/level_008/ic_deltab" > header.bin
sha256sum "$ref"/{inputs.sha256,artifacts.sha256} > parents.sha256
args=()
extra=()
if [[ $2 == pair ]];then
    half=$base/runs/g480_half_1763541
    grep -Fxq G480_HALF_COMPLETE "$half/COMPLETE"
    grep -Fxq a755e7e2222897953f953207ff2bb863d4977309 "$half/revision.txt"
    (cd "$half"; sha256sum -c --status artifacts.sha256 inputs.sha256)
    cmp "$half/zoom/selected_inputs.sha256" "$ref/zoom/selected_inputs.sha256"
    sha256sum "$half"/{inputs.sha256,artifacts.sha256} >> parents.sha256
    args=("$half/zoom")
    extra=(half.csv pairs.csv)
else
    test "$2" = base
fi
srun -n1 /home/kjhan/miniconda3/bin/python -IB "$tools.py" "${args[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 header.bin base.csv "${extra[@]}" > artifacts.sha256
echo "G480_TEMP_${2^^}" > COMPLETE
