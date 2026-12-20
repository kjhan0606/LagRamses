#!/bin/bash
#SBATCH --job-name=rar-ddo154-tide
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=20G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_tide_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_tide_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ddo154_tide.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/peak_ddo154_tide_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$#" -eq 4
level=$2
box=$3
edge=$4
case "$level:$box" in 10:256|11:256|12:256|11:512|12:512|13:512) ;; *) exit 1;; esac
case "$edge" in 8.5|10.5) ;; *) exit 1;; esac
echo "level=$level box=$box edge=$edge static periodic force only no namelist hydro snapshots or backups" > policy.txt
test "$(df -Pk . | awk 'NR==2 {print $4}')" -gt 2097152
function stage_input() {
    git -C "$repo" show "$rev:provenance/$1" > "$2"
}
stage_input tools/peak_ddo154_tide.f90 deep.f90
stage_input tools/peak_ddo154_tide.py curves.py
stage_input results/peak_disc_force_1775299/runtime200.f90 runtime200.f90
cmp runtime200.f90 "$base/analysis/peak_disc_force_1775299/runtime200.f90"
for f in source_contract.json star_profile_code.dat hi_profile_code.dat; do
    stage_input "results/ddo154_fixed_source_inputs_20261202/$f" "$f"
done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
mpiifx -qopenmp -fpp -I"$bin" -I"$build/source/patch/lagRamses" -DMORTON128 -DQUADHILBERT -check bounds -O1 -c deep.f90
read -ra args < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
for i in "${!args[@]}";do
 case "${args[i]}" in
 test_qumond_fixed_epoch.o) args[i]=deep.o;;
 test_qumond_fixed_epoch) args[i]=deep;;
 qumond_composite_runtime.o) args[i]=runtime.o;;
 *.o) args[i]="$bin/${args[i]}";;
 esac
done
test "${args[0]}" = mpiifx
src=$build/source/patch/lagRamses
sha256sum deep.f90 runtime200.f90 curves.py *.json *.dat "$build"/{objects.sha256,epoch0.log} > inputs.sha256
restart=200
 mpiifx -qopenmp -O3 -fpp -I"$bin" -I"$src" -DNVECTOR=32 -DNDIM=3 -DNPRE=8 -DNENER=0 -DNVAR=18 -DSOLVER=hydro -DLONGINT -DQUADHILBERT -DOUTPUT_PARTICLE_POTENTIAL -DMORTON128 -DHDF5 -DUSE_FFTW -DPHASE0_STELLAR_ENRICHMENT -c runtime$restart.f90 -o runtime.o
 "${args[@]}"
py=(env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" curves.py "$level" "$box"
sha256sum source.txt surface.bin deep >> inputs.sha256
srun --mpi=pmi2 -n1 ./deep "$level" "$box" "$edge" > solve.log 2>&1
test "$(grep -c SOLVE solve.log)" -eq 6
test "$(wc -l < checks.txt)" -eq 6
grep -q RAR_QUMOND_FFT_PRECOND_V1 solve.log
if grep -Ei 'nan|nonconvergence|failed to converge|error stop' solve.log; then exit 2; fi
sha256sum {disc,one,pair,uniform,disc_one,disc_pair}.bin > planes.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt inputs.sha256 source.txt checks.txt planes.sha256 solve.log > artifacts.sha256
echo DDO154_STATIC_FIELDS_SOLVED > COMPLETE
