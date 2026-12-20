#!/bin/bash
#SBATCH --job-name=rar-g434-dual
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_dual_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_dual_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
gate=$base/runs/lcdm_g434_fullphysics_preflight_1767663
prior=$base/runs/g434_slope_pair_W8MjlTtE
rev=$1
root=$2
py=/home/kjhan/miniconda3/bin/python
[[ $rev =~ ^[0-9a-f]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g434_dual_[A-Za-z0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_dual.sbatch)
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 8
echo "$SLURM_JOB_ID" > jobid.txt
cp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c staged.sha256
(cd "$prior"
 grep -Fxq 1791896 jobid.txt
 grep -Fxq G434_SLOPE_DIAGNOSTIC_ONLY COMPLETE
 grep -Fxq 9c3863be373cea69e04f0d81c81a81e514689dbd revision.txt
 sha256sum --strict --status -c staged.sha256 inputs.sha256 artifacts.sha256
 echo '6825edf752b9b51cbb81d43321d801b3ccb7f7a71007ad29d99069d3b88d96cf  ramses_final3d'|sha256sum --strict --status -c -)
cmp "$gate/ramses_final3d" "$prior/ramses_final3d"
cp "$prior"/{executable_revision.txt,analyze_tree.py,cooling.sh,fields.sha256,g434_verified_epoch.py} .
cp "$prior/audit.py" g434_slope_pair.py
cp "$prior/result.json" reference.json
show tools/g434_dual.py > audit.py
show tools/g434_dual.f90 > dual.f90
cmp trial/effective.nml <(sed 's/^  pressure_fix=.false.$/  pressure_fix=.true.\n  beta_fix=0.0d0/' "$prior/minmod/effective.nml")
sha256sum revision.txt jobid.txt job.sbatch staged.sha256 fields.sha256 *.py cooling.sh reference.json \
    executable_revision.txt "$prior"/{inputs.sha256,artifacts.sha256} >inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
build=$base/builds/g434_sink_popiii_1767659
donor=$base/builds/qumond_g434_fft_1764118
bin=$base/builds/paired_fft_1760792/source/bin
(cd "$build"
 grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 cmp revision.txt "$root/executable_revision.txt"
 cmp ramses_final3d "$gate/ramses_final3d")
(cd "$donor";sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
mpiifx --version > compiler.txt
cmp compiler.txt "$build/compiler.txt"
mpiifx -qopenmp -fpp -O1 -check bounds -I"$bin" -I"$build/patch/lagRamses" -c dual.f90
# Recreate the uninstrumented executable before adding the passive wrapper.
read -ra args < <(grep '^mpiifx .* -o ramses_final3d ' "$build/build.log")
test "${args[0]}" = mpiifx
for i in "${!args[@]}"; do
  case "${args[i]}" in
    *.o) if [[ ${args[i]} != /* ]];then args[i]="$build/${args[i]}";fi;;
  esac
done
"${args[@]}"
cmp ramses_final3d "$build/ramses_final3d"
sha256sum ramses_final3d > original.sha256
"${args[@]}" dual.o -Wl,--wrap=set_uold_
nm ramses_final3d > symbols.txt
grep -q ' T __wrap_set_uold_$' symbols.txt
sha256sum dual.f90 dual.o compiler.txt original.sha256 ramses_final3d "$build"/{artifacts.sha256,build.log} >> inputs.sha256
shopt -s nullglob
cd "$root"
sha256sum --strict --status -c staged.sha256 inputs.sha256
cd trial
for name in ic{8..12} ssp;do ln -s "$gate/$name" .;test ! -e "$name/ic_sink";done
test ! -e ic_sink
sha256sum --strict --status -c ../fields.sha256
export PHASE0_YIELD_TABLE="$PWD/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$PWD/ssp/snia_effective_ssp_runtime.nml"
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 8589934592
for key in pressure_fix=.true. beta_fix=0.0d0 nstepmax=8 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000;do
  grep -Fxq "  $key" effective.nml
done
echo "Group 434 minmod pressure_fix beta=0 diagnostic $PWD/effective.nml noutput=1 aout=1.1 (future), tout=1e100 foutput=fbackup=1e9 nstepmax=8. No dumps or backups. Total log and binary budget 4 GiB. Free bytes $free" |tee policy.txt
srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log \
  bash -c 'echo "MPI rank $SLURM_PROCID on $HOSTNAME"; exec ../ramses_final3d effective.nml 2>&1' </dev/null
dumps=(output_* backup_*)
test "${#dumps[@]}" = 0
bash ../cooling.sh . 8
awk '/^MPI rank / {print $3,$5}' rank_*.log |sort -n > placement.txt
awk 'NR-1!=$1 || !length($2) {exit 1} END {if(NR!=8)exit 1}' placement.txt
env -u LD_LIBRARY_PATH "$py" -IsB ../analyze_tree.py . --ranks 8 --expected-cdm 75559226 > tree.json
sha256sum --strict --status -c ../fields.sha256
cd "$root"
sha256sum --strict --status -c inputs.sha256 staged.sha256
env -u LD_LIBRARY_PATH "$py" -IsB audit.py >result.json
sha256sum inputs.sha256 result.json trial/{rank_*.log,policy.txt,tree.json,placement.txt,sink_tree_audit_rank*.txt} >artifacts.sha256
echo G434_DUAL_DIAGNOSTIC_ONLY >COMPLETE
