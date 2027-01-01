#!/bin/bash
#SBATCH --job-name=rar-bimond-g451-tracks
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --dependency=afterok:1921361
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_tracks_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_tracks_%j.err
set -Eeuo pipefail
umask 077
module purge
module load gnu14 openmpi5 fftw/3.3.10
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
phase=$base/analysis/bimond_g451_phases_1920970
reader=$base/runs/bimond_g451_reader_1921361
py=/home/kjhan/miniconda3/bin/python
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show tests/bimond/music_tracks.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
(cd "$phase"; test ! -e FAILED; grep -Fxq BIMOND_G451_PHASES_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$reader"; test ! -e FAILED; grep -Fxq BIMOND_G451_PARTICLE_READER_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 reader_inputs.sha256 parents.sha256 setup.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 100*1024**2 ))
out=$base/analysis/bimond_g451_tracks_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
echo "Linear tracer integration in memory. Zero snapshots and backups. Free bytes $free." >policy.txt
for f in music_tracks test_shared_tracks test_shared_native test_chart_fft chart_particles chart_cells; do
    show "tests/bimond/$f.py" >"$f.py"
done
for f in bimond_shared bimond_chart_fft bimond_chart_fields; do
    show "patch/lagRamses/$f.f90" >"$f.f90"
done
sha256sum "$phase"/{COMPLETE,artifacts.sha256,comparison.json,common.npz,relative.npz} \
          "$reader"/{COMPLETE,artifacts.sha256,input.json,output_00001/data_00001.h5} >parents.sha256
gfortran --version >compiler.txt
gfortran -std=f2008 -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -I"$FFTW_INC" -c bimond_shared.f90 bimond_chart_fft.f90
gfortran -std=f2008 -O2 -fcheck=all -fPIC -shared bimond_shared.o bimond_chart_fft.o bimond_chart_fields.f90 \
    -L"$FFTW_LIB" -Wl,-rpath,"$FFTW_LIB" -lfftw3 -o chart.so
ln -s chart.so direct.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BIMOND_SHARED_LIB="$out/chart.so" BIMOND_GRID_TEST=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
ldd chart.so >linked.txt
grep -Fq "$FFTW_LIB/libfftw3.so" linked.txt
sha256sum job.sbatch revision.txt compiler.txt linked.txt policy.txt parents.sha256 *.py *.f90 chart.so >inputs.sha256
"$py" -sB -m unittest -v test_shared_native test_shared_tracks test_chart_fft >tests.txt 2>&1
srun --ntasks=1 --cpus-per-task=1 "$py" -IsB music_tracks.py "$phase" "$reader" >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 tests.txt comparison.json >artifacts.sha256
echo BIMOND_G451_TRACKS_VERIFIED >COMPLETE
