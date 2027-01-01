#!/bin/bash
#SBATCH --job-name=rar-bimond-chart-fft
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_chart_fft_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_chart_fft_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load gnu14 openmpi5 fftw/3.3.10
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
camb=$project/code/lagCAMB
rev=$1
lag=8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(git -C "$repo" show "$rev:tests/bimond/chart_fft.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
((free>32*1024*1024))
out=$base/analysis/bimond_chart_fft_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" "$lag" >revisions.txt
echo "Linear scalar FFT test. No simulation snapshots or backups. Free bytes $free." >policy.txt
for f in test_chart_fft.py verify_chart_fft.py; do
    git -C "$repo" show "$rev:tests/bimond/$f" >"$f"
done
for f in bimond_chart_fft.f90 bimond_chart_fields.f90 bimond_shared.f90;do
    git -C "$repo" show "$rev:patch/lagRamses/$f" >"$f"
done
for f in bimond_shared_dust.py bimond_dust_growth.py; do
    git -C "$camb" show "$lag:camb/$f" >"$f"
done
native=$base/analysis/bimond_native_mode_1920194
dust=$base/analysis/bimond_dust_growth_1920095
(cd "$native"; test ! -e FAILED; grep -Fxq BIMOND_NATIVE_MODE_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 cmp bimond_shared.f90 "$out/bimond_shared.f90"
 cmp bimond_chart_fields.f90 "$out/bimond_chart_fields.f90")
(cd "$dust"; test ! -e FAILED; grep -Fxq BIMOND_DUST_GROWTH_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 source.sha256
 cmp camb/bimond_shared_dust.py "$out/bimond_shared_dust.py"
 cmp camb/bimond_dust_growth.py "$out/bimond_dust_growth.py")
sha256sum "$native"/{COMPLETE,artifacts.sha256,comparison.json} "$dust"/{COMPLETE,artifacts.sha256,constraint.json} >parents.sha256
gfortran --version >compiler.txt
gfortran -std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror -shared -fPIC -I"$FFTW_INC" \
    bimond_shared.f90 bimond_chart_fft.f90 -L"$FFTW_LIB" -Wl,-rpath,"$FFTW_LIB" -lfftw3 -o chart.so
gfortran -std=f2008 -O2 -fcheck=all -shared -fPIC bimond_chart_fields.f90 -o direct.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BIMOND_GRID_TEST=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
ldd chart.so >linked.txt
grep -Fq "$FFTW_LIB/libfftw3.so" linked.txt
sha256sum parents.sha256 job.sbatch policy.txt compiler.txt linked.txt revisions.txt *.f90 *.py *.so >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB test_chart_fft.py -v >tests.txt 2>&1
srun --ntasks=1 --cpus-per-task=1 "$py" -IsB verify_chart_fft.py >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 tests.txt comparison.json >artifacts.sha256
echo BIMOND_CHART_FFT_VERIFIED >COMPLETE
