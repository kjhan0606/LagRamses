#!/bin/bash
#SBATCH --job-name=rar-faceid
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_faceid_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_faceid_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
build_id=${2:?verified diagnostic build}
[[ $build_id =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_faceid_replay.sbatch")
build=$base/builds/peak_faceid_$build_id
reference=$base/runs/peak_eint_replay_1780304
(cd "$build"; grep -Fxq FACEID_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$reference"; grep -Fxq LIMITED_REPLAY_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/runs/peak_faceid_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cp "$build/ramses_final3d" .
sed 's/^ nstepmax=10$/ nstepmax=1/' "$reference/effective.nml" > effective.nml
cmp <(sed 's/^ nstepmax=1$/ nstepmax=10/' effective.nml) "$reference/effective.nml"
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. rt=.false. \
    'radiation_transport='\''none'\''' levelmin=8 levelmax=8 'nstepmax=1' noutput=1 \
    aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 use_mond=.false. \
    use_fftw=.true. abort_on_mg_nonconvergence=.true. 'riemann='\''hllc'\''' \
    pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. \
    smbh=.false. create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
ln -s "$reference/ic8" ic8
ln -s "$reference/ssp" ssp
for name in peak_faceid_check peak_limit_check; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
budget=1073741824
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt $((2*budget))
printf '%s\n' "One fixed L8 LCDM step. $out/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No snapshots or backups. Budget=$budget free=$free." > output_policy.txt
printf '%s\n' "nodes=${SLURM_JOB_NODELIST:-unknown}" "node_count=${SLURM_JOB_NUM_NODES:-unknown}" > allocation.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt ramses_final3d *.py \
    ic8/ic_* ssp/* "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
/home/kjhan/miniconda3/bin/python -IsB peak_limit_check.py 1 > limit.json
/home/kjhan/miniconda3/bin/python -IsB peak_faceid_check.py > faces.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . | cut -f1)" -lt "$budget"
sha256sum inputs.sha256 allocation.txt timing.txt limit.json faces.json rank_*.log > artifacts.sha256
printf '%s\n' FACEID_REPLAY_VERIFIED > COMPLETE
