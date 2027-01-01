#!/bin/bash
#SBATCH --job-name=rar-bimond-cont
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_continuum_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_continuum_%j.err
set -Eeuo pipefail
umask 077
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
lagcamb=$root/code/lagCAMB
rev=$1
camb_rev=3b564484730b298bf259fd3a752f65b6560fd48f
script=tests/bimond/rational_continuum.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$script")
base=/gpfs/kjhan/RAR_QUMOND
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
out=$base/analysis/bimond_continuum_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" "$camb_rev" > revisions.txt
test "$(df -B1 --output=avail "$out" | tail -1)" -gt 134217728
git -C "$repo" archive "$rev" patch/lagRamses/bimond_rational.f90 \
    tests/bimond/{rational_continuum,rational_reference,analyze_qumond_spherical_reference}.py | tar -xf -
git -C "$lagcamb" show "$camb_rev:camb/bimond_history.py" > bimond_history.py
fftw=/home/kjhan/miniconda3
gfortran --version > compiler.txt
sha256sum job.sbatch revisions.txt compiler.txt bimond_history.py patch/lagRamses/bimond_rational.f90 \
    tests/bimond/*.py "$fftw"/include/fftw3.f03 "$fftw"/lib/libfftw3.so > inputs.sha256
gfortran -O2 -fcheck=all -fPIC -shared -I"$fftw/include" patch/lagRamses/bimond_rational.f90 \
    -L"$fftw/lib" -Wl,-rpath,"$fftw/lib" -lfftw3 -o rational.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$fftw/bin/python" -sB tests/bimond/rational_continuum.py rational.so bimond_history.py > continuum.json &
continuum=$!
plane_status=0
"$fftw/bin/python" -sB tests/bimond/rational_continuum.py rational.so bimond_history.py --weak-plane > weak_plane.json || plane_status=$?
continuum_status=0
wait "$continuum" || continuum_status=$?
((plane_status == 0 && continuum_status == 0))
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 rational.so continuum.json weak_plane.json > artifacts.sha256
printf 'BIMOND_RATIONAL_CONTINUUM_VERIFIED\n' > COMPLETE
