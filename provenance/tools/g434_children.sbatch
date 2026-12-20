#!/bin/bash
#SBATCH --job-name=rar-g434-children
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_children_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_children_%j.err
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
cmp "$0" <(show tools/g434_children.sbatch)
out=$base/analysis/g434_children_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Local transport from the measured step 276 gas. No cosmological evolution or dumps. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show results/g434_q276_1793793/checkpoint.sha256 >checkpoint.sha256
sha256sum --strict --status -c checkpoint.sha256
show results/g434_recheck_1794919/sources.sha256 >sources.sha256
sha256sum --strict --status -c sources.sha256
show results/g434_recheck_1794919/observed.json >observed.json
show results/g434_cold_1794939/response.csv >cold.csv
cp "$base/runs/g434_qwork_CnHthPSQ/rank_1.log" .
for f in g434_local g434_qwork lcdm_g205_spatial_refinement_z49 g434_children;do show "tools/$f.py" >"$f.py";done
sha256sum *.py rank_1.log observed.json cold.csv >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB -c '
import runpy,sys,numpy as np
sys.path.insert(0,".")
s=runpy.run_path("g434_local.py")["stencil"]
np.savetxt("region.dat",[s[i,j,k] for k in range(-3,4) for j in range(-3,4) for i in range(-3,4)])
' "$base/runs/qumond_g434_sources_1765640/output_00006/data_00006.h5" --capture
for f in mesh.json history.csv faces.csv;do cmp "$f" <(show results/g434_local_1794924/"$f");done
git -C "$repo" show "$rev:patch/lagRamses/qumond_child_limit.inc" >qumond_child_limit.inc
sha256sum region.dat qumond_child_limit.inc stencil.dat target.dat >>inputs.sha256
show tools/g434_children.f90 >driver.f90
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
unset RAR_SLOPE_COUNTS
/home/kjhan/miniconda3/bin/python -IsB g434_children.py
sha256sum --strict --status -c inputs.sha256
cmp transport.csv <(show results/g434_children_1795390/transport.csv)
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 driver.f90 g434_children.py transport.csv refinement.csv limited.csv budgets.txt cases.txt checkpoint.sha256 sources.sha256 >artifacts.sha256
echo G434_LOCAL_PROLONGATION_ONLY >COMPLETE
