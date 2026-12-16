#!/bin/bash
#SBATCH --job-name=rar-g480-four
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_four_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_four_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_four.sbatch")
out=$base/analysis/g480_four_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/g480_{temp,moments,budget,four}.py | tar -xf -
shift
dirs=()
for kind in CONTROL HALF QUARTER EIGHTH; do
    [[ $1 =~ ^[0-9]+$ ]]
    d=$base/runs/g480_region_run_$1
    grep -Fxq "G480_REGION_${kind}_COMPLETE" "$d/COMPLETE"
    case "$kind" in
        EIGHTH) grep -Fxq e2453b3063b207a297ac81815986f643888e263e "$d/revision.txt" ;;
        *) grep -Fxq 65b7d5a69fca0380e063466f3645d7296a4cb613 "$d/revision.txt" ;;
    esac
    if [[ $kind == CONTROL ]]; then
        cp "$d/zoom/header.bin" .
        cp "$d/zoom/ssp.sha256" .
    fi
    cmp "$d/zoom/header.bin" header.bin
    cmp "$d/zoom/ssp.sha256" ssp.sha256
    (cd "$d"; sha256sum -c --status inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256,zoom/region.csv} >> parents.sha256
    dirs+=("$d")
    shift
done
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -Bs provenance/tools/g480_four.py "${dirs[@]}"
prior=$base/analysis/g480_moments_1763748
grep -Fxq G480_MOMENTS_COMPLETE "$prior/COMPLETE"
(cd "$prior"; sha256sum -c --status artifacts.sha256)
cmp control.csv "$prior/comparison.csv"
sha256sum "$prior/artifacts.sha256" >> parents.sha256
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 header.bin ssp.sha256 control.csv comparison.csv tracks.csv offsets.csv > artifacts.sha256
echo G480_FOUR_COMPLETE > COMPLETE
