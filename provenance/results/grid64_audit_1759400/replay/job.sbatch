#!/bin/bash
#SBATCH --job-name=rar-mass64
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_mass64_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_mass64_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_mass64.sbatch")
root=$base/runs/lcdm_grid64_links_1759279
built=$base/builds/paired_grid64_1758659
prior=$base/runs/paired_grid64_from_1758659
check() {
    (cd "$built"
     echo "c0b01a8ec7f414aedb01185ef48641b678cb0079109b3ba24abcb928cda9d70b  inputs.sha256"|sha256sum --status -c
     sha256sum --status -c inputs.sha256 paired_inputs.sha256)
    (cd "$prior"
     echo "9f6542c4276cd5d560751910276c89ca07ddb2b9c8b2839531cbae07ae6d8103  lcdm/raw.sha256"|sha256sum --status -c
     sha256sum --status -c lcdm/raw.sha256 lcdm/inputs.sha256 stage.sha256)
    for l in ic6 ic7;do test "$(readlink -e "$root/$l")" = "$built/paired/lcdm/$l";done
    cmp "$root/run/effective.nml" "$prior/lcdm/run/effective.nml"
}
check
cd "$root"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
test -z "$(find run -mindepth 1 ! -name effective.nml -print -quit)"
mkdir execution
trap 'if [[ ! -e COMPLETE ]];then touch REVIEW_REQUIRED;fi' EXIT
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "job=$SLURM_JOB_ID build=$built free=$free" > launch.txt
echo "Short adiabatic LCDM inventory, 60 steps, no dumps. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero snapshot bytes. $root/run/effective.nml" > policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
cp -a "$built/source" source
test "$(git -C source rev-parse HEAD)" = 3050ba5849fe64672bd9d564321e8b1ed336878e
test "$(git -C source diff --name-only HEAD)" = patch/lagRamses/amr_step.jaehyun.f90
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
git -C "$repo" show "$rev:provenance/tools/lcdm_mass64.py" > lcdm_mass64.py
python3 -IB lcdm_mass64.py
git -C source diff > diagnostic.patch
source source/provenance/tools/rar_uniform_cpu_build.sh
cmp build_options.txt "$built/build_options.txt"
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
grep -Fq ' -c ../patch/cuRamses/diag_eint.f90' make.log
grep -aFq RAR_CDM_EXACT_V2 "$exe"
cp "$exe" execution/
sha256sum job.sbatch revision.txt policy.txt launch.txt *.py *.patch make.log build_options.txt execution/* run/effective.nml > inputs.sha256
for key in ${!RAR_@};do unset "$key";done
export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
(cd run; srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores ../execution/ramses_final3d effective.nml </dev/null >run.log 2>&1)
check
sha256sum --status -c inputs.sha256
test -z "$(find run \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
for s in 'Run completed' 'FFT direct solve DONE' 'FFTW3 CPU direct Poisson solver enabled' 'IC/namelist omega_b consistent';do grep -Fq "$s" run/run.log;done
if grep -Ei 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' run/run.log;then exit 5;fi
grep RAR_CDM_EXACT_V2 run/run.log > exact.txt
test "$(wc -l < exact.txt)" = 121
# Match the original inventory and preceding mass replay at all 121 stages.
mass=$base/runs/lcdm_grid64_inventory_1759262
(cd "$mass"; sha256sum --status -c raw.sha256 inputs.sha256)
cmp <(awk '{$1="RAR_CDM_EXACT_V1";print $1,$2,$3,$4,$5,$6,$7,$8,$10,$11}' exact.txt) <(awk '{$1=$1;print}' "$mass/exact.txt")
cmp <(grep -A11 'RAR_GLOBAL_INVENTORY_V1' run/run.log) <(grep -A11 'RAR_GLOBAL_INVENTORY_V1' "$prior/lcdm/run/run.log")
for f in gas_base.bin entropy.bin;do cmp "run/$f" "$prior/lcdm/run/$f";done
sha256sum inputs.sha256 exact.txt run/* > raw.sha256
echo LCDM_MASS_REPLAY > COMPLETE
