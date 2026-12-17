#!/bin/bash
#SBATCH --job-name=rar-sink-summary-small
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_summary_small_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_summary_small_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?full analysis revision}
build=$base/builds/g434_sink_popiii_${2:?build job}
donor=$base/runs/g434_sink_tree_audit_1766872
runner=provenance/tools/g434_sink_tree_summary_small.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$build"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$donor"; sha256sum -c --status inputs.sha256)
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
root=$base/runs/g434_sink_tree_summary_small_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$build/revision.txt" executable_revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/g434_sink_tree_summary.py" > analyze.py
for dir in ic3 ic4 ssp; do ln -s "$donor/$dir" "$dir"; done
for mode in exact summary; do
    mkdir "$mode"
    cp "$donor/r8_new/"{effective.nml,ic_sink} "$mode/"
    sed -i 's/^ nstepmax=0$/ nstepmax=1/' "$mode/effective.nml"
    grep -Fxq ' nstepmax=1' "$mode/effective.nml"
    for setting in 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000'; do
        grep -Fxq " $setting" "$mode/effective.nml"
    done
done
printf '%s\n' 'Same small eight-rank CDM+gas+loaded-BH fixture twice, one accepted step, exact and aggregate tree audits.' 'No snapshots or backups expected. Effective namelists in exact/ and summary/.' > output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt analyze.py output_policy.txt exact/{effective.nml,ic_sink} summary/{effective.nml,ic_sink} "$build/ramses_final3d" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
for mode in exact summary; do
    export RAR_SINK_TREE_AUDIT=summary
    if [[ $mode == exact ]]; then export RAR_SINK_TREE_AUDIT=1; fi
    (cd "$mode"; srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1)
    for marker in 'RAR_SINK_TREE_APPEND_REBUILD_V1' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" "$mode/run.log"; done
    if grep -Eiq 'ERROR:|FATAL:|failed to converge|NaN/Inf detected|MPI_ABORT' "$mode/run.log"; then exit 1; fi
    shopt -s nullglob
    files=("$mode"/output_[0-9]* "$mode"/backup_[0-9]*)
    test "${#files[@]}" = 0
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B analyze.py summary --ranks 8 --exact-reference exact > summary.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 summary.json exact/{run.log,sink_tree_audit_rank*.txt} summary/{run.log,sink_tree_audit_rank*.txt} > artifacts.sha256
echo SINK_TREE_AGGREGATE_SMALL_VERIFIED > COMPLETE
