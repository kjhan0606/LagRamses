#!/bin/bash
#SBATCH --job-name=rar-source-compression
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_source_compression_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_source_compression_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_source_compression.sbatch)
out=$base/analysis/peak_source_compression_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 268435456
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read initial conditions and pre-hydro samples. No simulation, snapshots or backups. 32 MiB allowance." >policy.txt
show tools/peak_source_compression.py >measure.py
cdm=$base/analysis/peak_ellipsoid_cdm_1800708
overlap=$base/analysis/peak_ellipsoid_overlap_1800787
for p in "$cdm" "$overlap";do
    test ! -e "$p/FAILED"
    cmp "$p/artifacts.sha256" <(show "results/$(basename "$p")/artifacts.sha256")
    (cd "$p"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq 'TIER_CDM_MEASURED ellipsoid' "$cdm/COMPLETE"
grep -Fxq INITIAL_FORCE_OVERLAP_VERIFIED "$overlap/COMPLETE"
for p in "$overlap/l" "$overlap/sphere/l";do
    (cd "$p"; sha256sum --strict --status -c logs.sha256)
done
for p in "$cdm/zoom" "$cdm/zoom/original";do
    (cd "$p"; sha256sum --strict --status -c products.sha256)
done
sha256sum "$cdm/artifacts.sha256" "$overlap/artifacts.sha256" >parents.sha256
/home/kjhan/miniconda3/bin/python -sB measure.py "$cdm" "$overlap" >summary.json
sha256sum job.sbatch revision.txt parents.sha256 policy.txt measure.py summary.json >artifacts.sha256
echo SOURCE_COMPRESSION_VERIFIED >COMPLETE
