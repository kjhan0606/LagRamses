#!/bin/bash
#SBATCH --job-name=rar-wave-dt-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_wave_timestep_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_wave_timestep_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
scan=$2
scan_revision=$3
reference=1762360
[[ "$scan" =~ ^[0-9]+$ && "$scan_revision" =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_wave_timestep.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
out=$base/analysis/paired_wave_timestep_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/{paired_wave_timestep,paired_wave_coolcheck}.py | tar xf -
for job in "$reference" "$scan"; do
    for index in 0 1 2 3; do
        path=$base/runs/paired_wave_cooling_${job}_$index
        (
            cd "$path"
            grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE
            if [[ "$job" == "$scan" ]]; then grep -Fxq "$scan_revision" revision.txt; fi
            sha256sum --status -c inputs.sha256 parents.sha256 full/artifacts.sha256
        )
        sha256sum "$path"/{inputs,parents}.sha256 "$path/full/artifacts.sha256" >> parents.sha256
    done
done
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EsB provenance/tools/paired_wave_timestep.py "$base/runs" "$reference" "$scan" > summary.json
sha256sum --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 provenance/tools/*.py summary.json response.csv > artifacts.sha256
echo QUMOND_TIMESTEP_RESPONSE_MEASURED > COMPLETE
