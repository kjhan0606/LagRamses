#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-maps
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_maps_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_maps_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
frame_file=${2:-frame.csv}
expected=${3:-55}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_dr2h_maps.sbatch")
base=/gpfs/kjhan/RAR_QUMOND
avail=$(df -B1 --output=avail "$base"|tail -1)
test "$avail" -gt "$((1024**3))"
out=$base/analysis/rar_p2_dr2h_maps_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_wallaby_mom0_fetch,rar_paper2_wallaby_maps,rar_paper2_wallaby_map_audit}.py provenance/results/wallaby_dr2h_paper2_frame | tar xf -
frame=provenance/results/wallaby_dr2h_paper2_frame
(cd "$frame" && sha256sum --strict --status -c inputs.sha256)
sha256sum provenance/tools/*.py "$frame/$frame_file" "$frame/source_metadata.csv" job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_maps.py "$frame/$frame_file" maps --expected "$expected" > retrieval_summary.txt
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_map_audit.py "$frame/$frame_file" "$frame/source_metadata.csv" manifest.csv maps --expected "$expected" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 located.csv manifest.csv retrieval_summary.txt map_audit.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR2H_PAPER2_MAP_AUDIT_COMPLETE > COMPLETE
