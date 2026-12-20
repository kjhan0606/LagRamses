#!/bin/bash
#SBATCH --job-name=rar-g434-work-match
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_work_match_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_work_match_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
gate=$base/runs/lcdm_g434_fullphysics_preflight_1767663
prior=$base/runs/g434_courant_giOlc6Lh
rev=$1
root=$2
py=/home/kjhan/miniconda3/bin/python
[[ $rev =~ ^[0-9a-f]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g434_work_match_[A-Za-z0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_work_match.sbatch)
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 8
echo "$SLURM_JOB_ID" > jobid.txt
cp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c staged.sha256
build=$base/builds/g434_work_$3
[[ $3 =~ ^[0-9]+$ ]]
q=$base/runs/qumond_g434_sources_1765639
target=$q/output_00005/data_00005.h5
(cd "$prior"
 grep -Fxq 1792736 jobid.txt
 grep -Fxq G434_COURANT_DIAGNOSTIC_ONLY COMPLETE
 grep -Fxq 49197ea7e510548762dbb67f36363f647395a2f1 revision.txt
 sha256sum --strict --status -c staged.sha256 inputs.sha256 artifacts.sha256)
if ! grep -Fq '"status": "no_recorded_alert_over_reference_span"' "$prior/result.json"; then
    cp "$prior/result.json" reference.json
    echo "Short CFL trial failed its physical or time coverage check. No calculation." >HOLD
    sha256sum job.sbatch revision.txt staged.sha256 reference.json HOLD > hold.sha256
    exit 2
fi
(cd "$build"
 grep -Fxq G434_WORK_FIXTURE_VERIFIED COMPLETE
 cmp job.sbatch <(show tools/g434_work_build.sbatch)
 cmp work.f90 <(show tools/g434_work.f90)
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$q"
 grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
 sha256sum --strict --status -c checkpoint.sha256
 grep -Fxq '09d5c4d099aef63ef7c408f7e43adb5a8ad17491ca96f5dcf4202f80defddff0  output_00005/data_00005.h5' checkpoint.sha256)
cp "$prior"/{executable_revision.txt,analyze_tree.py,cooling.sh,fields.sha256,g434_verified_epoch.py,g434_slope_pair.py} .
cmp "$gate/ramses_final3d" "$prior/ramses_final3d"
cmp "$build/executable_revision.txt" executable_revision.txt
cp "$build/ramses_final3d" .
cp "$prior/result.json" reference.json
show results/g434_verified_epoch_1791873/epoch.json > epoch.json
show tools/g434_work.py > audit.py
cmp trial/effective.nml <(sed -e 's/^  nstepmax=38$/  nstepmax=128/' \
 -e 's/^  aout=1.1$/  aout=0.0150190075407252/' -e '/^  noutput=1$/a\  match_aout=.true.' "$prior/trial/effective.nml")
sha256sum revision.txt jobid.txt job.sbatch staged.sha256 fields.sha256 *.py cooling.sh reference.json epoch.json \
 executable_revision.txt ramses_final3d "$prior"/{inputs.sha256,artifacts.sha256} "$build"/{inputs.sha256,artifacts.sha256} "$q/checkpoint.sha256" > inputs.sha256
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
env -u LD_LIBRARY_PATH "$py" -IsB audit.py gate "$target"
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
test "$free" -gt 137438953472
for key in pressure_fix=.false. courant_factor=0.1 nremap=40 slope_type=1 nstepmax=128 noutput=1 match_aout=.true. aout=0.0150190075407252 tout=1.0d100 foutput=1000000000 fbackup=1000000000;do
  grep -Fxq "  $key" effective.nml
done
echo "Group 434 minmod CFL=0.1 nremap=40 z=65.5823 match $PWD/effective.nml noutput=1 aout=0.0150190075407252 tout=1e100 foutput=fbackup=1e9 nstepmax=128. One dump (~23 GiB, max 64 GiB), zero backups, 4 GiB log allowance. Free bytes $free" |tee policy.txt
srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log \
  bash -c 'echo "MPI rank $SLURM_PROCID on $HOSTNAME"; exec ../ramses_final3d effective.nml 2>&1' </dev/null
dumps=(output_* backup_*)
test "${#dumps[@]}" = 1
grep -Fxq 00001 output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -lt 68719476736
bash ../cooling.sh . 8
awk '/^MPI rank / {print $3,$5}' rank_*.log |sort -n > placement.txt
awk 'NR-1!=$1 || !length($2) {exit 1} END {if(NR!=8)exit 1}' placement.txt
env -u LD_LIBRARY_PATH "$py" -IsB ../analyze_tree.py . --ranks 8 --expected-cdm 75559226 > tree.json
sha256sum --strict --status -c ../fields.sha256
cd "$root"
sha256sum --strict --status -c inputs.sha256 staged.sha256
env -u LD_LIBRARY_PATH "$py" -IsB audit.py measure "$target" > thermal.txt
sha256sum inputs.sha256 result.json work.json thermal.txt trial/{rank_*.log,policy.txt,tree.json,placement.txt,sink_tree_audit_rank*.txt} > artifacts.sha256
sha256sum trial/output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > checkpoint.sha256
if grep -Fxq thermal_hold thermal.txt; then
  echo G434_WORK_THERMAL_HOLD >HOLD
  exit 2
fi
grep -Fxq matched_thermal_checks_passed thermal.txt
echo G434_WORK_MATCHED_THERMAL_CHECKS >COMPLETE
