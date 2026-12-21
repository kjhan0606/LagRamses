#!/bin/bash
#SBATCH --job-name=rar-bimond-disc
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --array=0-2
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_ddo154_disc_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_ddo154_disc_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/bimond_ddo154_disc.sbatch")
case ${SLURM_ARRAY_TASK_ID:?} in
    0) box=20; mesh=64;;
    1) box=20; mesh=128;;
    2) box=40; mesh=128;;
    3) box=40; mesh=256;;
    4) box=80; mesh=256;;
    *) exit 2;;
esac
out=$base/analysis/bimond_ddo154_disc_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
source=provenance/results/ddo154_fixed_source_inputs_20261202
files=(patch/lagRamses/bimond_rational.f90 provenance/tools/{bimond_ddo154_disc,ngc2403_fr02_periodic_boxes,analyze_qumond_spherical_reference}.py
       "$source"/{source_contract.json,star_profile_code.dat,hi_profile_code.dat})
git -C "$repo" archive "$rev" "${files[@]}" |tar xf -
if (( SLURM_ARRAY_TASK_ID >= 3 )); then
    # Reuse the exact historic source profiles, force kernel, and ring interpolation.
    legacy=75bb499e8e1985d58e37c993eefb001c0040db31
    git -C "$repo" archive "$legacy" patch/lagRamses/bimond_rational.f90 "$source" \
        provenance/tools/{ngc2403_fr02_periodic_boxes,analyze_qumond_spherical_reference}.py | tar xf -
fi
module purge
module load gnu13/13.2.0
fftw=/home/kjhan/miniconda3
gfortran --version > compiler.txt
printf '%s\n' "DDO154 fixed star and gas source, box=$box kpc mesh=$mesh, native rational and QUMOND-equivalent gravity branches with prescribed co-spatial twin fractions 0,0.25,1. No observed velocity measurements, no simulation snapshots or backups." > output_policy.txt
sha256sum "${files[@]}" job.sbatch revision.txt compiler.txt output_policy.txt "$fftw/include/fftw3.f03" "$fftw/lib/libfftw3.so" > inputs.sha256
gfortran -O2 -fcheck=all -fPIC -shared -I"$fftw/include" patch/lagRamses/bimond_rational.f90 \
    -L"$fftw/lib" -Wl,-rpath,"$fftw/lib" -lfftw3 -o rational.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$fftw/bin/python" -sB provenance/tools/bimond_ddo154_disc.py rational.so "$source" --box "$box" --mesh "$mesh"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 rational.so summary.json curves.csv > artifacts.sha256
echo BIMOND_DDO154_FIXED_DISC_CHECKED > COMPLETE
