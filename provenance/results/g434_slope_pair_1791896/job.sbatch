#!/bin/bash
#SBATCH --job-name=rar-g434-slope
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=02:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_slope_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_slope_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
gate=$base/runs/lcdm_g434_fullphysics_preflight_1767663
old=$base/runs/lcdm_g434_fullphysics_fresh_1767882
donor=$base/runs/lcdm_g434_twelve_from_1752802
rev=$1
root=$2
py=/home/kjhan/miniconda3/bin/python
[[ $rev =~ ^[0-9a-f]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g434_slope_pair_[A-Za-z0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_slope_pair.sbatch)
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 8
echo "$SLURM_JOB_ID" > jobid.txt
cp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c staged.sha256
cmp "$gate/effective.nml" <(show results/lcdm_g434_fullphysics_preflight_1767663/effective.nml)
cmp "$gate/inputs.sha256" <(show results/lcdm_g434_fullphysics_preflight_1767663/inputs.sha256)
(cd "$gate";grep -Fxq LCDM_G434_FULLPHYSICS_APPEND_FIRSTSTEP_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
show results/lcdm_g434_fullphysics_fresh_1767882/artifacts.sha256 | grep '  run.log$' > historical.sha256
(cd "$old";sha256sum --strict --status -c "$root/historical.sha256")
cmp "$gate/ramses_final3d" "$old/ramses_final3d"
cmp moncen/effective.nml <(sed 's/^  nstepmax=1$/  nstepmax=8/' "$gate/effective.nml")
cmp minmod/effective.nml <(sed 's/^  slope_type=2$/  slope_type=1/' moncen/effective.nml)
(cd "$donor/zoom"
 echo '1f5c20e2b12b63a8e786dfc39b476774e948231435401db7dab53a9b5c397c3b  matched.sha256' | sha256sum --strict --status -c -
 grep '  selected_inputs.sha256$' matched.sha256 | sha256sum --strict --status -c -)
# The matched deck overrides the original pvar_00001 and adds three tracers.
sed -E '/ic_pvar/d;s@ics/level_0*([0-9]+)/@ic\1/@' "$donor/zoom/selected_inputs.sha256" > fields.sha256
grep -E '  (ic[0-9]+/|\.\./ssp/)' "$donor/zoom/matched.sha256" | sed 's@  ../ssp/@  ssp/@' >> fields.sha256
test "$(grep -c '  ic[0-9]' fields.sha256)" = 75
test "$(grep -c '  ssp/' fields.sha256)" = 4
show tools/g434_slope_pair.py > audit.py
show tools/g434_verified_epoch.py > g434_verified_epoch.py
show tools/astra_check_cooling_logs.sh > cooling.sh
cp "$gate"/{analyze_tree.py,ramses_final3d,executable_revision.txt} .
env -u LD_LIBRARY_PATH "$py" -IsB audit.py "$old/run.log" test > historical.txt
sha256sum revision.txt jobid.txt job.sbatch staged.sha256 fields.sha256 *.py cooling.sh historical.* \
  executable_revision.txt ramses_final3d "$gate/inputs.sha256" > inputs.sha256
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
shopt -s nullglob
for mode in moncen minmod; do
  cd "$root"
  sha256sum --strict --status -c staged.sha256 inputs.sha256
  cd "$mode"
  for name in ic{8..12} ssp;do ln -s "$gate/$name" .;test ! -e "$name/ic_sink";done
  test ! -e ic_sink
  sha256sum --strict --status -c ../fields.sha256
  export PHASE0_YIELD_TABLE="$PWD/ssp/phase0_yields.dat"
  export PHASE0_SNIA_RUNTIME_CONTRACT="$PWD/ssp/snia_effective_ssp_runtime.nml"
  free=$(df -B1 --output=avail .|tail -1)
  test "$free" -gt 8589934592
  for key in nstepmax=8 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000;do
    grep -Fxq "  $key" effective.nml
  done
  echo "Group 434 short diagnostic $PWD/effective.nml noutput=1 aout=1.1 (future), tout=1e100 foutput=fbackup=1e9 nstepmax=8. No dumps or backups. Total log and binary budget 4 GiB. Free bytes $free" |tee policy.txt
  srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log \
    bash -c 'echo "MPI rank $SLURM_PROCID on $HOSTNAME"; exec ../ramses_final3d effective.nml 2>&1' </dev/null
  dumps=(output_* backup_*)
  test "${#dumps[@]}" = 0
  bash ../cooling.sh . 8
  awk '/^MPI rank / {print $3,$5}' rank_*.log |sort -n > placement.txt
  awk 'NR-1!=$1 || !length($2) {exit 1} END {if(NR!=8)exit 1}' placement.txt
  env -u LD_LIBRARY_PATH "$py" -IsB ../analyze_tree.py . --ranks 8 --expected-cdm 75559226 > tree.json
  sha256sum --strict --status -c ../fields.sha256
done
cd "$root"
cmp moncen/placement.txt minmod/placement.txt
sha256sum --strict --status -c staged.sha256 inputs.sha256
env -u LD_LIBRARY_PATH "$py" -IsB audit.py "$old/run.log" > result.json
sha256sum inputs.sha256 result.json {moncen,minmod}/{rank_*.log,policy.txt,tree.json,placement.txt,sink_tree_audit_rank*.txt} > artifacts.sha256
echo G434_SLOPE_DIAGNOSTIC_ONLY > COMPLETE
