#!/bin/bash
#SBATCH --job-name=rar-long-retry
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_long_retry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_long_retry_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_long_retry.sbatch")
build=$base/builds/peak_retry_1778496
ref=$base/runs/peak_parent_qepoch_minmod_long_1777187
(cd "$ref";sha256sum --strict --status -c inputs.sha256;grep -q 'nonpositive raw evolving gas internal energy' rank_12.log)
(cd "$build";grep -Fxq RETRY_RELINK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256;grep -Fq 'slope_type/=1' flux.patch)
out=$base/runs/peak_long_retry_$SLURM_JOB_ID
cd "$out"
mkdir claimed
trap 'touch FAILED' ERR
dt=0.0425
case "$mode" in
    long_gate)
        cmp effective.nml <(sed 's/^ nstepmax=800$/ nstepmax=2/;s/^ aout=0.020$/ aout=1.1/' "$ref/effective.nml")
        policy='two steps, aout=1.1 zero dumps';budget=1073741824;retry=exercise;;
    long_replay|long_fine)
        gate=$base/runs/peak_long_retry_$3
        (cd "$gate";grep -Fxq LONG_GATE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        cmp "$gate/ramses_final3d" "$build/ramses_final3d"
        cap=800
        if [[ $mode == long_fine ]];then
            cap=1600
            dt=0.02125
            coarse=$base/runs/peak_long_retry_1778502
            (cd "$coarse";grep -Fxq LONG_REPLAY_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
            cmp "$coarse/ramses_final3d" "$build/ramses_final3d"
            cmp "$coarse/effective.nml" "$ref/effective.nml"
        fi
        cmp effective.nml <(sed "s/^ nstepmax=800$/ nstepmax=$cap/" "$ref/effective.nml")
        policy="nstepmax=$cap dt=$dt aout=0.020 one HDF5 dump near z49, 3.4 GiB";budget=8589934592;retry=auto;;
    *) exit 2;;
esac
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
echo "$out/effective.nml Uniform minmod retry $policy noutput=1 tout=1e100 foutput=fbackup=1e9 no backups budget=$budget free=$free" > output_policy.txt
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$build"/{ramses_final3d,flux.patch,donor_source_revision.txt} .
cp "$ref"/{selection.json,executable_revisions.txt,peak_parent_epoch.py} .
cp -r "$ref"/{tests,provenance} .
ln -s "$ref"/{ic8,ssp} .
ln -s "$ref/rank_0.log" previous.log
git -C "$repo" show "$rev:provenance/tools/peak_retry_check.py" > check.py
sha256sum previous.log flux.patch donor_source_revision.txt selection.json job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_UNIFORM_RETRY=$retry
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=$dt RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
! compgen -G "backup_*" >/dev/null || exit 1
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
if [[ $mode == long_gate ]];then
    ! compgen -G "output_*[0-9]" >/dev/null || exit 1
    env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE "$py" -sB -c 'import json;from pathlib import Path;from g434_qumond_parent_target import audit;print(json.dumps(audit(Path("rank_0.log"),"gate"),indent=2))' > summary.json
else
    test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
    test -s output_00001/data_00001.h5
    env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE "$py" -sB peak_parent_epoch.py q > summary.json
fi
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE "$py" -sB check.py "$mode" > checks.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum rank_*.log > logs.sha256
sha256sum inputs.sha256 effective.nml executable_revisions.txt donor_source_revision.txt job.sbatch revision.txt output_policy.txt summary.json timing.txt checks.json logs.sha256 > artifacts.sha256
if [[ $mode != long_gate ]];then
    sha256sum output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >> artifacts.sha256
fi
echo "${mode^^}_VERIFIED" > COMPLETE
