#!/bin/bash
#SBATCH --job-name=rar-q-split-work
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_split_old_work_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_split_old_work_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned analysis revision}
build=$base/builds/qumond_split_old_work_${2:?verified relink job}
mode=split
script=provenance/tools/qumond_split_old_work
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
(cd "$build"; grep -Fxq QUMOND_SPLIT_OLD_WORK_RELINK_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256)
prior=$base/runs/g434_qumond_parent_later_1767929
marker=G434_PARENT_LATER_TARGET_VERIFIED
restart=2; steps=40
(cd "$prior"; grep -Fxq "$marker" COMPLETE; sha256sum -c --status inputs.sha256 artifacts.sha256)
py=/home/kjhan/miniconda3/bin/python
start=$("$py" -c 'import json,sys; d=json.load(open(sys.argv[1])); print(d.get("final_coarse_step",d["steps"]))' "$prior/summary.json")
[[ "$start" =~ ^[0-9]+$ ]]
maxstep=$((start+steps))
output=$(printf 'output_%05d' "$restart")
index=$(printf '%05d' "$restart")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 1073741824
root=$base/runs/qumond_split_old_work_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$mode" > mode.txt
printf '%s\n' "$build" > build_path.txt
printf '%s\n' "$prior" > prior_path.txt
cp "$0" job.sbatch
ln -s "$prior"/{ic8,ssp} .
ln -s "$build/ramses_final3d" .
mkdir "$output"
for file in COMPLETE "data_${index}.h5" "info_${index}.txt"; do ln -s "$prior/$output/$file" "$output/$file"; done
sed -e "s/^ nrestart=.*/ nrestart=$restart/" -e '/^ informat=/d' -e '/^ outformat=/a\ informat="hdf5"' \
    -e "s/^ nstepmax=.*/ nstepmax=$maxstep/" -e 's/^ aout=.*/ aout=1.1/' \
    -e "s/^ riemann=.*/ riemann='llf'/" -e 's/^ slope_type=.*/ slope_type=0/' "$prior/effective.nml" > effective.nml
for line in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. sink_AGN=.false. agn=.false. smbh=.false. \
    dust_mass_enabled=.false. rt=.false. cooling=.true. metal=.true. use_mond=.true. use_fftw=.true. 'm_refine=-1.' \
    levelmin=8 levelmax=9 "riemann='llf'" slope_type=0 pressure_fix=.false. "nrestart=$restart" "nstepmax=$maxstep" \
    noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$line" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' "Conservative old-state gravity work experiment from verified step 810, uniform LLF slope zero. Original source mode and timestep cap retained." \
    "effective_namelist=$root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 nstepmax=$maxstep" \
    "No new simulation snapshots or backups; budget=1 GiB free_bytes=$free." > output_policy.txt
cat output_policy.txt
git -C "$repo" show "$rev:$script.py" > audit.py
sha256sum job.sbatch revision.txt mode.txt prior_path.txt build_path.txt effective.nml output_policy.txt audit.py \
    "$prior/artifacts.sha256" "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_SPLIT_OLD_WORK=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
status=0
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt || status=$?
printf '%s\n' "$status" > native_exit.txt
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1 && test "${#backups[@]}" = 0
test -L "$output/data_${index}.h5"
env -u LD_LIBRARY_PATH "$py" -B audit.py "$root" "$status" "$start" "$steps" > summary.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 summary.json native_exit.txt timing.txt launcher.log rank_*.log > artifacts.sha256
echo QUMOND_SPLIT_OLD_WORK_MEASURED > COMPLETE
