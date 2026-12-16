#!/bin/bash
#SBATCH --job-name=rar-g480-pressure
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_pressure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_pressure_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
tools=provenance/tools/g480_pressure_by_step
cmp "$0" <(git -C "$repo" show "$rev:$tools.sbatch")
out=$base/analysis/g480_pressure_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:$tools.py" > check.py
git -C "$repo" show "$rev:provenance/results/g480_twelve_1763185/zoom/ledger.csv" > reference.csv
echo 'c6238288aff9f4426d4fb15000754e00680457405d92dba033232c8f1f5ec965  reference.csv' | sha256sum -c -
sha256sum reference.csv check.py > parents.sha256
files=()
if [[ $2 == run ]]; then
    parent=$base/runs/g480_pfix_run_1763411
    (cd "$parent"
     grep -Fxq G480_PFIX_RUN_COMPLETE COMPLETE
     grep -Fxq baaf19c459cc261ad4992258ea5f11fe0786bd19 revision.txt
     sha256sum -c --status artifacts.sha256
     cp zoom/pressure.csv "$out"
     grep '  zoom/pressure.csv$' artifacts.sha256 | sed 's|  zoom/|  |' >> "$out/parents.sha256")
    files=(steps.csv)
else
    test "$2" = test
fi
sha256sum -c parents.sha256
srun -n1 /home/kjhan/miniconda3/bin/python -IB check.py "$2" > report.txt
cat report.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 report.txt "${files[@]}" > artifacts.sha256
echo "G480_PRESSURE_${2^^}_COMPLETE" > COMPLETE
