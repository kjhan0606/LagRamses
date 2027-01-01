#!/bin/bash
#SBATCH --job-name=rar-bimond-dust-grid
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_dust_grid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_dust_grid_%j.err
set -euo pipefail
umask 077
ulimit -c 0
module purge
module load gnu14 openmpi5 fftw/3.3.10
project=/home/kjhan/BackUP/rar
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
camb=$project/code/lagCAMB
rev=$1
lag=8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show tests/bimond/music_dust_grid.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
ic=$base/initial_conditions/g451_l13_ic_pair_1912083
out=$base/analysis/bimond_g451_dust_grid_$SLURM_JOB_ID
free=$(df -B1 --output=avail "$base"|tail -1)
(( free > 64*1024**2 ))
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" "$lag" >revisions.txt
echo "Linear dust transfer only. No snapshots or backups. Free bytes $free." >policy.txt
grep -Fxq G451_L13_IC_PAIR_VERIFIED "$ic/COMPLETE"
cmp "$ic/noise.sha256" <(show provenance/results/g451_l13_ic_pair_1912083/noise.sha256)
grep '  wnoise_0008.bin$' "$ic/noise.sha256" >base.sha256
cmp base.sha256 <(show provenance/results/g451_music_longwaves_1918895/noise.sha256)
(cd "$ic/l"; sha256sum --strict --status -c "$out/base.sha256")
for f in music_dust_grid test_dust_grid test_shared_matter test_shared_native test_shared_tracks verify_music_modes music_modes test_chart_fft; do
    show tests/bimond/$f.py >"$f.py"
done
for f in bimond_chart_fields bimond_chart_fft bimond_shared; do show patch/lagRamses/$f.f90 >"$f.f90";done
for f in bimond_shared_dust bimond_dust_growth; do git -C "$camb" show "$lag:camb/$f.py" >"$f.py";done
gfortran --version >compiler.txt
gfortran -std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror -shared -fPIC -I"$FFTW_INC" bimond_shared.f90 bimond_chart_fft.f90 -L"$FFTW_LIB" -Wl,-rpath,"$FFTW_LIB" -lfftw3 -o chart.so
gfortran -std=f2008 -O2 -fcheck=all -shared -fPIC bimond_chart_fields.f90 -o direct.so
gfortran -std=f2008 -O2 -fcheck=all -shared -fPIC bimond_shared.f90 bimond_chart_fields.f90 -o shared.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BIMOND_GRID_TEST=1 BIMOND_SHARED_LIB="$out/shared.so"
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
ldd chart.so >linked.txt
grep -Fq "$FFTW_LIB/libfftw3.so" linked.txt
py=/home/kjhan/miniconda3/bin/python
sha256sum job.sbatch compiler.txt linked.txt revisions.txt base.sha256 policy.txt *.py *.f90 *.so >inputs.sha256
"$py" -sB -m unittest -v test_dust_grid test_chart_fft test_shared_native test_shared_tracks test_shared_matter >tests.txt 2>&1
srun --ntasks=1 --cpus-per-task=2 "$py" -IsB music_dust_grid.py "$ic/l/wnoise_0008.bin" >comparison.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 tests.txt comparison.json >artifacts.sha256
echo BIMOND_DUST_GRID_VERIFIED >COMPLETE
