#!/bin/bash
#SBATCH --job-name=rar-birth-uniform
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_birth_uniform_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_birth_uniform_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_birth_uniform_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_birth_uniform.sbatch")
cp "$0" job.sbatch
echo "$1" >revision.txt
for file in peak_uniform_force peak_birth_uniform peak_birth_fields lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$file.py" >"$file.py"
done
git -C "$repo" show "$1:provenance/results/peak_birth_release_1791347/summary.json" >baseline.json
git -C "$repo" show "$1:provenance/results/peak_birth_fields_1791367/summary.json" > reference.json
export MPLCONFIGDIR="$root/mpl" MPLBACKEND=Agg
for job in 1791358 1791359 1791360; do
    d=$base/runs/peak_birth_release_$job
    (cd "$d"
        grep -Fxq BIRTH_RELEASE_MEASURED COMPLETE
        grep -Fxq 9235371945f03bbbe421e09438e292a6d1a43b08 revision.txt
        sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256
    )
    sha256sum "$d"/{logs.sha256,artifacts.sha256,inputs.sha256} >>sources.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EsB peak_birth_uniform.py >summary.json
sha256sum job.sbatch revision.txt sources.sha256 *.py baseline.json reference.json summary.json >artifacts.sha256
echo DENSE_FORCE_UNIFORM_VERIFIED >COMPLETE
