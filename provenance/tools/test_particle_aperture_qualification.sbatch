#!/bin/bash
#SBATCH --job-name=rar-particle-qualification
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_particle_qualification_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_particle_qualification_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/test_particle_aperture_qualification.sbatch")
out=$base/analysis/rar_particle_qualification_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
for p in rar_particle_aperture test_particle_aperture_qualification; do
    git -C "$repo" show "$rev:provenance/tools/$p.py" > "$p.py"
done
sha256sum job.sbatch revision.txt *.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB test_particle_aperture_qualification.py > result.txt
grep -Fxq PARTICLE_RESOLUTION_QUALIFICATION_TEST_PASSED result.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 result.txt > artifacts.sha256
echo PARTICLE_RESOLUTION_QUALIFICATION_VERIFIED > COMPLETE
