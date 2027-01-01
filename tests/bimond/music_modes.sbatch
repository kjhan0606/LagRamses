#!/bin/bash
#SBATCH --job-name=rar-bimond-g451-phases
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_phases_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_phases_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:tests/bimond/music_modes.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
((free>32*1024*1024))
out=$base/analysis/bimond_g451_phases_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" "$lag" >revisions.txt
echo "G451 linear pressureless response test with arbitrary normalization. No simulation snapshots or backups. Free bytes $free." >policy.txt
for f in test_chart_fft.py music_modes.py test_music_modes.py verify_music_modes.py; do
    git -C "$repo" show "$rev:tests/bimond/$f" >"$f"
done
for f in bimond_chart_fft.f90 bimond_chart_fields.f90 bimond_shared.f90;do
    git -C "$repo" show "$rev:patch/lagRamses/$f" >"$f"
done
for f in bimond_shared_dust.py bimond_dust_growth.py; do
    git -C "$camb" show "$lag:camb/$f" >"$f"
done
fft=$base/analysis/bimond_chart_fft_1920752
ic=$base/initial_conditions/g451_l13_ic_pair_1912083
uniform=$base/analysis/g451_music_longwaves_1918895
planes=$uniform/full/ic_deltab_axis.tsv
(cd "$fft"; test ! -e FAILED; grep -Fxq BIMOND_CHART_FFT_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 for f in *.f90 test_chart_fft.py bimond_shared_dust.py bimond_dust_growth.py; do cmp "$f" "$out/$f"; done)
for d in "$ic" "$uniform";do
    test ! -e "$d/FAILED"
    for f in artifacts.sha256 noise.sha256; do
        cmp "$d/$f" <(git -C "$repo" show "$rev:provenance/results/${d##*/}/$f")
    done
done
grep -Fxq G451_LONG_WAVE_UNIFORM_IC_VERIFIED "$uniform/COMPLETE"
grep -Fxq G451_L13_IC_PAIR_VERIFIED "$ic/COMPLETE"
(cd "$ic"
 grep -E '  (noise.sha256|inputs.sha256)$' artifacts.sha256 >"$out/metadata.sha256"
 test "$(wc -l <"$out/metadata.sha256")" = 2
 sha256sum --strict --status -c "$out/metadata.sha256"
 grep -E '  ([lq]/music.conf|phase_prefix.json)$' inputs.sha256 >"$out/configs.sha256"
 test "$(wc -l <"$out/configs.sha256")" = 3
 sha256sum --strict --status -c "$out/configs.sha256"
 grep '  wnoise_0008.bin$' noise.sha256 >"$out/base.sha256"
 cmp "$out/base.sha256" "$uniform/noise.sha256"
 cd l; sha256sum --strict --status -c "$out/base.sha256")
cmp "$planes" <(git -C "$repo" show "$rev:provenance/results/g451_music_longwaves_1918895/full/ic_deltab_axis.tsv")
sha256sum "$fft"/{COMPLETE,artifacts.sha256,comparison.json} "$ic"/{COMPLETE,noise.sha256,phase_prefix.json,l/music.conf,q/music.conf} "$planes" >parents.sha256
gfortran --version >compiler.txt
gfortran -std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror -shared -fPIC -I"$FFTW_INC" \
    bimond_shared.f90 bimond_chart_fft.f90 -L"$FFTW_LIB" -Wl,-rpath,"$FFTW_LIB" -lfftw3 -o chart.so
gfortran -std=f2008 -O2 -fcheck=all -shared -fPIC bimond_chart_fields.f90 -o direct.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BIMOND_GRID_TEST=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
ldd chart.so >linked.txt
grep -Fq "$FFTW_LIB/libfftw3.so" linked.txt
sha256sum metadata.sha256 configs.sha256 base.sha256 parents.sha256 job.sbatch policy.txt compiler.txt linked.txt revisions.txt *.f90 *.py *.so >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB test_music_modes.py -v >tests.txt 2>&1
srun --ntasks=1 --cpus-per-task=1 "$py" -IsB verify_music_modes.py "$ic" "$planes" >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 tests.txt comparison.json axis.json common.npz relative.npz >artifacts.sha256
echo BIMOND_G451_PHASES_VERIFIED >COMPLETE
