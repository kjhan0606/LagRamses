#!/bin/bash
#SBATCH --job-name=rar-vel-reader
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_velocity_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_velocity_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_velocity_reader.sbatch")
root=$base/analysis/astra_velocity_reader_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "Failure at line $LINENO" >&2' ERR
test "$SLURM_NTASKS" = 16
test "$(df -B1 --output=avail .|tail -1)" -gt 8589934592
echo 'Two reader initializations. Zero evolution, dumps or backups. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Owner keys 0.82 GiB, budget 4 GiB with 8 GiB free.' >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
q=$base/runs/peak_dual_series_1782177
swap=$base/analysis/astra_velocity_prepare_1782422
build=$base/builds/peak_dual_birth_1776581
(cd "$q";echo '0ae81fe43381a5531d1337ee0d836f9979a4dabeb1ce17f1ca8dbb4c30c37ba7  inputs.sha256'|sha256sum --status -c -
 sha256sum --status --strict -c inputs.sha256)
(cd "$swap";grep -Fxq MATCHED_VELOCITY_SWAP_READY COMPLETE
 echo 'c69e127b700df51a97dddda1d83c871592430fbbe9a3b1fbe205f7338f7d13c5  artifacts.sha256'|sha256sum --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
(cd "$build"
 echo 'b589b7a05877294504a17975dfbbda0ceacc15b361e84686357ccf7fdeccc91d  objects.sha256'|sha256sum --status -c -
 echo '49a90e1238fa73543b799350107be33bb4829eb897cace1a0ffd812a25c3e4a6  make.log'|sha256sum --status -c -
 sha256sum --strict --status -c artifacts.sha256 objects.sha256
 cmp source/patch/lagRamses/qumond_composite_runtime.f90 <(git -C "$repo" show 458ee76b:patch/lagRamses/qumond_composite_runtime.f90))
for f in astra_velocity_reader.{inc,py} astra_velocity_swap.py lcdm_g205_spatial_refinement_z49.py;do
 git -C "$repo" show "$rev:provenance/tools/$f" >"$f"
done
ln -s "$build"/source/bin/*.o .
cp "$build"/source/bin/*.mod .
cp "$swap/swap.json" .
ln -s "$q/ssp" .
sed 's/^ foutput=8$/ foutput=1000000000/' "$q/effective.nml" >effective.nml
for key in nstepmax=9 nrestart=0 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
 hydro=.true. use_mond=.true. sink=.true. agn=.true. metal=.true. rt=.false. dust_mass_enabled=.false. \
 rar_composite_birth=.true. rar_birth_level=14 rar_birth_cut=0.5 cooling=.true. cooling_varmax=4.0d0;do
 grep -Fxq "$key" <(sed 's/^ *//' effective.nml)
done
sha256sum *.py *.inc revision.txt job.sbatch effective.nml policy.txt swap.json "$swap/fields.sha256" "$q/inputs.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=14

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_SECANT_GUESS=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
TIMEFORMAT='elapsed_seconds=%R'
"$py" -sB astra_velocity_reader.py "$build" >build.log 2>&1
for run in original swap;do
 src=$q
 if [[ $run == swap ]];then src=$swap;fi
 mkdir "$run"
 (cd "$run"
  for f in ic{8..14};do ln -s "$src/$f" .;done
  ln -s ../ssp .
  cp ../effective.nml .
  srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ../probe effective.nml </dev/null >launcher.log 2>&1
  test -z "$(find . -maxdepth 1 \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
  test "$(find . -name 'keys_*'|wc -l)" = 112
  if grep -Eiq 'FATAL:|ERROR:|MPI_ABORT' rank_*.log;then exit 1;fi)
done
env -u LD_LIBRARY_PATH "$py" -sB astra_velocity_reader.py > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 4294967296
sha256sum {original,swap}/{effective.nml,rank_*.log,keys_*} >reader.sha256
sha256sum inputs.sha256 reader.sha256 probe.f90 probe summary.json >artifacts.sha256
echo MATCHED_INITIAL_LEAVES_VERIFIED > COMPLETE
