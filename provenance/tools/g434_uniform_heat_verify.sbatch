#!/bin/bash
#SBATCH --job-name=rar-g434-heat-verify
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_heat_verify_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_heat_verify_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pinned revision}
job=${2:?Prior uniform heat job}
[[ "$job" =~ ^[1-9][0-9]*$ ]]
tool=provenance/tools/g434_uniform_heat
cmp "$0" <(git -C "$repo" show "$rev:${tool}_verify.sbatch")
parent=$base/analysis/g434_uniform_heat_$job
fine=$base/runs/qumond_g434_sources_1764616/rank_0.log
coarse=$base/runs/qumond_g434_sources_1765335/rank_0.log
(cd "$parent"; sha256sum --strict --status -c inputs.sha256)
test -z "$(find "$parent" -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
out=$base/analysis/g434_uniform_heat_verify_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
for p in "$parent"/{adiabatic,radiative}/{coarse,fine,finer}; do
    grep -Fq 'Run completed' "$p/run.log"
    ! grep -Ei 'failed to converge|NaN/Inf detected|FATAL:|ERROR:|Too many iterations in solve_cooling' "$p/run.log"
    d=${p#"$parent"/}
    mkdir -p "$d"
    ln -s "$p/run.log" "$p"/gravity_kicks_*.tsv "$d/"
done
sha256sum job.sbatch revision.txt "$tool.py" "$parent/inputs.sha256" "$fine" "$coarse" \
    */*/run.log */*/gravity_kicks_*.tsv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" analyze "$out" --zoom-logs "$fine" "$coarse"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 heating.json > artifacts.sha256
printf 'G434_UNIFORM_HEAT_VERIFIED\n' > COMPLETE
