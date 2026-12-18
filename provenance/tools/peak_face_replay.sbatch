#!/bin/bash
#SBATCH --job-name=rar-face-local
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_face_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_face_replay_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_face_replay.sbatch")
src=$base/runs/peak_eint_replay_1780226
(cd "$src";grep -Fxq NEIGHBOUR_CAPTURE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/peak_face_replay_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src/faces.txt" .
sha256sum "$src/artifacts.sha256" > source.sha256
for f in peak_face_kernel.f90 peak_face_replay.f90 peak_face_replay.py;do
    git -C "$repo" show "$rev:provenance/tools/$f" > "$f"
done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
ifx --version > compiler.txt
ifx -O2 -fp-model strict -check bounds -traceback peak_face_kernel.f90 peak_face_replay.f90 -o replay
./replay <faces.txt > limited.txt
export OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB peak_face_replay.py > summary.json
sha256sum job.sbatch revision.txt compiler.txt source.sha256 *.f90 *.py faces.txt limited.txt summary.json > artifacts.sha256
echo LOCAL_FACE_TEST_VERIFIED > COMPLETE
