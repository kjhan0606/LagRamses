#!/bin/bash
#SBATCH --job-name=rar-fr02-cross
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_fr02_cross_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_fr02_cross_%j.err
#SBATCH --no-requeue
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_fr02_cross.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/peak_fr02_cross_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ml=$2
case "$ml" in 0.5|0.7) ;; *) exit 1;; esac
case "$3" in coarse) levels="9cross 10cross";; fine) levels=11cross;; *) exit 1;; esac
test "$#" -eq 3
echo "ML=$ml levels=$levels static periodic force only no namelist hydro snapshots or backups" > policy.txt
test "$(df -Pk . | awk 'NR==2 {print $4}')" -gt 1048576
function stage_input() {
    git -C "$repo" show "$rev:provenance/$1" > "$2"
}
stage_input tools/peak_fr02_amr.f90 deep.f90
stage_input tools/peak_fr02_amr.py curves.py
stage_input results/peak_disc_force_1775299/runtime200.f90 runtime200.f90
cmp runtime200.f90 "$base/analysis/peak_disc_force_1775299/runtime200.f90"
for f in source_contract.json star_profile_code.dat hi_profile_code.dat; do
    stage_input "results/rar_ngc2403_fr02_recovery_20261108/gate512/$f" "$f"
done
stage_input results/ngc2403_ml_newton_1284238/summary.json units.json
stage_input results/peak_disc_spacing_1781435/curves.csv uniform.csv
stage_input results/peak_disc_spacing_1781435/summary.json uniform.json
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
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
sha256sum deep.f90 runtime200.f90 curves.py *.json *.dat uniform.csv "$build"/{objects.sha256,epoch0.log} > inputs.sha256
restart=200
 mpiifx -qopenmp -O3 -fpp -I"$bin" -I"$src" -DNVECTOR=32 -DNDIM=3 -DNPRE=8 -DNENER=0 -DNVAR=18 -DSOLVER=hydro -DLONGINT -DQUADHILBERT -DOUTPUT_PARTICLE_POTENTIAL -DMORTON128 -DHDF5 -DUSE_FFTW -DPHASE0_STELLAR_ENRICHMENT -c runtime$restart.f90 -o runtime.o
 "${args[@]}"
py=(env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" curves.py prepare
sha256sum source.txt surface.bin deep >> inputs.sha256
for label in $levels; do
    l=${label%%[a-z]*}
    edge=${label#"$l"}
    mkdir "L$label"
    (
        cd "L$label"
        ln -s ../{source.txt,surface.bin,source_contract.json,units.json,uniform.csv,uniform.json} .
        srun --mpi=pmi2 -n1 ../deep "$l" "$ml" "$edge" > solve.log 2>&1
        grep -q SOLVE solve.log
        grep -q RAR_QUMOND_FFT_PRECOND_V1 solve.log
        if grep -Ei 'nan|nonconvergence|failed to converge|error stop' solve.log; then exit 2; fi
        awk '$1=="FINE_EDGE_KPC" {count++; if ($2!=2) exit 1} END {if(count!=1) exit 1}' solve.log
        test -s plane.txt
        sha256sum plane.txt > plane.sha256
        cat solve.log
        sha256sum --strict --status -c plane.sha256
    )
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt inputs.sha256 source.txt L*/{solve.log,plane.sha256} > artifacts.sha256
echo FR02_CROSS_SOLVED > COMPLETE
