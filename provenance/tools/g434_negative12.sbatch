#!/bin/bash
#SBATCH --job-name=rar-neg12
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_negative12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_negative12_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
root=/gpfs/kjhan/RAR_QUMOND/analysis/g434_negative12_$SLURM_JOB_ID
p=/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_twelve_from_1752802/zoom
cmp "$0" <(git show "$1:provenance/tools/g434_negative12.sbatch")
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
cp "$p"/{raw.sha256,inputs.sha256,run.log,effective.nml} .
echo 'b1984045060d8a868b5b27add297e63666c68cbc11acc7d32f0e38afe8523e6c  run.log' | sha256sum -c --status
sha256sum -c --status raw.sha256
git -C "$repo" archive "$1" 'provenance/tools/*.py' | tar -xf -
for f in elapsed.json header.bin;do
    git -C "$repo" show "$1:provenance/results/lcdm_g434_stellar_start_1752802/clock/$f" > "$f"
done
head -c 56 "$p/ic8/ic_deltab" | cmp header.bin -
cmp effective.nml <(git -C "$repo" show "$1:provenance/results/lcdm_g434_twelve_1753530/effective.nml")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -EB provenance/tools/g434_negative12.py
"$py" -EB provenance/tools/g434_elapsed12.py > clock.json
sha256sum job.sbatch revision.txt raw.sha256 adaptive.json clock.json negatives.txt > results.sha256
echo FAILED_PHYSICS_DIAGNOSTICS_ONLY > DIAGNOSIS
