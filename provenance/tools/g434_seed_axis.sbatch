#!/bin/bash
#SBATCH --job-name=rar-g434-seedaxis
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_axis_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_axis_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/g434_seed_axis_${SLURM_JOB_ID:?}
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/g434_seed_axis.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
module load gnu13
git -C "$repo" archive "$1" provenance/tools/g434_seed_kernel.py provenance/tools/g434_seed_axis.py patch/lagRamses/{amr_parameters.jaehyun.f90,sink_particle.kjhan.f90,amr_index.h} | tar -xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py patch/lagRamses/* > inputs.sha256
/home/kjhan/miniconda3/bin/python -EB provenance/tools/g434_seed_axis.py
gfortran --version > compiler.txt
gfortran -O0 -fcheck=all -ffpe-trap=invalid,zero,overflow -ffree-line-length-none -DNDIM=3 -Ipatch/lagRamses axis.F90 -o kernel
./kernel > cases.txt
sha256sum -c --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 cases.txt compiler.txt axis.F90 > results.sha256
echo G434_SEED_AXIS_COMPLETE > COMPLETE
