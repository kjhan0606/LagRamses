#!/bin/bash
#SBATCH --job-name=rar-lowz-candidate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_lowz_candidate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_lowz_candidate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_sink_popiii_${2:?Pass build job}
donor=$base/runs/g434_popiii_steps_1752410
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_lowz_candidate.sbatch")
(cd "$build"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$donor"; echo '154c6256b9ed3062ca71617510d95cfcb5c6c8e3498fa425b5c17b05f542d0d7  inputs.sha256' | sha256sum --strict --status -c; sha256sum --strict --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/runs/g434_lowz_candidate_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$build/ramses_final3d" .
cp -r "$donor/ssp" ssp
cp "$donor/allow/effective.nml" parent.nml
for f in lcdm_g434_seed_pair.py g434_lowz_candidate_prepare.py g434_lowz_candidate_check.py; do git -C "$repo" show "$revision:provenance/tools/$f" > "$f"; done
python3 -EB lcdm_g434_seed_pair.py > effective_paths.txt
for case in zero subgrid_off subgrid_on edge low; do
 mkdir -p "$case/run"
 ln -s ../ssp "$case/ssp"
 cp -r "$donor"/{ic3,ic4} "$case/"
 cp off/{effective.nml,ic_sink} "$case/run/"
 grep -Fxq ' nstepmax=4' "$case/run/effective.nml"
done
python3 -EB g434_lowz_candidate_prepare.py > prepared.json
printf '%s\n' "$revision" > revision.txt
printf 'Synthetic z49 baryon+CDM, one loaded sink, five source-policy and initial Z controls; nstepmax=4. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. No snapshots or backups. Reserve 2 GiB. Free bytes %s.\n' "$free" > output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d parent.nml output_policy.txt prepared.json *.py ssp/* */ic*/ic_* */run/effective.nml */run/ic_sink > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=1
for case in zero subgrid_off subgrid_on edge low; do
 export RAR_STELLAR_LOWZ_TABLE_FLOOR=0
 if [[ $case == subgrid_on ]]; then export RAR_STELLAR_LOWZ_TABLE_FLOOR=1; fi
 status=0
 (cd "$case/run"; srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores ../../ramses_final3d effective.nml > run.log 2>&1) || status=$?
 printf '%s\n' "$status" > "$case/run/srun.status"
done
sha256sum --strict --status -c inputs.sha256
test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))"
python3 -EB g434_lowz_candidate_check.py . > summary.json
sha256sum inputs.sha256 summary.json */run/run.log */run/srun.status */run/sink_tree_audit_rank*.txt > artifacts.sha256
printf '%s\n' LOWZ_SOURCE_POLICY_DIAGNOSTIC_NOT_PRODUCTION > COMPLETE
