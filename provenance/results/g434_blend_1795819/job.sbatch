#!/bin/bash
#SBATCH --job-name=rar-g434-blend
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_blend_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_blend_%j.err
set -Eeuo pipefail
umask 077
module purge
ulimit -s unlimited
ulimit -c 0
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_blend.sbatch)
out=$base/analysis/g434_blend_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Replay one local MUSCL update from checkpoint 276. No evolution or dumps. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show results/g434_q276_1793793/checkpoint.sha256 >checkpoint.sha256
sha256sum --strict --status -c checkpoint.sha256
show results/g434_local_1794924/mesh.json >mesh.json
show results/g434_flux_1794928/flux.txt >reference.txt
show results/g434_cold_1794939/response.csv >prior.csv
for f in g434_cold g434_advect lcdm_g205_spatial_refinement_z49;do show "tools/$f.py" >"$f.py";done
sha256sum *.py mesh.json reference.txt prior.csv >inputs.sha256
show tools/g434_advect.f90 >driver.f90
show tools/g434_exchange.patch >exchange.patch
patch -s --fuzz=0 driver.f90 <exchange.patch
show tools/g434_exchange.py >test.py
show results/g434_advect_1795317/transport.csv >expected.csv
sha256sum test.py driver.f90 exchange.patch expected.csv >>inputs.sha256
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_STACKSIZE=128M
build=$base/builds/qumond_g434_fft_1764118
bin=$base/builds/paired_fft_1760792/source/bin
(cd "$build"; sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
mpiifx --version >compiler.txt
cmp compiler.txt "$build/compiler.txt"
mpiifx -qopenmp -fpp -O1 -check bounds -I"$base/runs/rar_hilbert_restore_1763964" -I"$bin" -I"$bin/../patch/lagRamses" -c driver.f90
read -ra args < <(grep '^mpiifx .* -o ramses_final3d ' "$build/build.log")
test "${args[0]}" = mpiifx
for i in "${!args[@]}"; do
    case "${args[i]}" in
        *.o) if [[ ${args[i]} != /* ]];then args[i]="$build/${args[i]}";fi;;
    esac
done
"${args[@]}"
cmp ramses_final3d "$build/ramses_final3d"
main=0
for i in "${!args[@]}";do
  case "${args[i]}" in
    */ramses.o) args[i]=driver.o;main=$((main+1));;
    ramses_final3d) args[i]=driver;;
  esac
done
test "$main" = 1
"${args[@]}"
sha256sum driver "$build"/{artifacts.sha256,reference_objects.sha256,build.log} >>inputs.sha256
show tools/g434_blend.py >blend.py
show results/g434_exchange_1795796/exchange.csv >prior_exchange.csv
show results/g434_expand_1795351/gradients.csv >gradients.csv
show results/g434_expand_1795351/expansion.csv >expansion.csv
sha256sum blend.py prior_exchange.csv gradients.csv expansion.csv >>inputs.sha256
unset RAR_SLOPE_COUNTS
/home/kjhan/miniconda3/bin/python -IsB blend.py "$base/runs/qumond_g434_sources_1765640/output_00006/data_00006.h5"
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 checkpoint.sha256 driver.f90 coverage.json response.csv g434_advect.py transport.csv test.py exchange.patch exchange.csv blend.py local.csv smooth.csv >artifacts.sha256
echo G434_BLEND_STEP_276_VERIFIED >COMPLETE
