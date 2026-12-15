#!/bin/bash
#SBATCH --job-name=rar-g480-id
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_id_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_id_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
build=$base/builds/g480_id_1761052
old=$base/runs/g480_tight_1760953
ref=provenance/results/g480_tight_1760953
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_id_pair.sbatch")
test "$SLURM_NTASKS" = 8
grep -Fxq G480_ID_BUILD_ONLY "$build/COMPLETE"
grep -Fxq runner=274ba4628f5c4aba58b80225f3fcbc144a16c351 "$build/revisions.txt"
(cd "$build"; sha256sum -c --status artifacts.sha256)
cmp "$old/snapshot.sha256" <(git -C "$repo" show "$rev:$ref/launch/snapshot.sha256")
(cd "$old"; sha256sum -c --status inputs.sha256 snapshot.sha256 parents.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 17179869184
root=$base/runs/g480_id_pair_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
mkdir resume
cp "$build/ramses_final3d" "$old/target.xyz" .
cmp ramses_final3d "$build/ramses_final3d"
ic=$base/initial_conditions/dmo_g480_l11_1758457
grep -Fxq G480_DMO_IC_VERIFIED "$ic/COMPLETE"
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256)
for i in 8 9 10 11; do ln -s "$ic/ics/level_$(printf '%03d' "$i")" "ic$i"; done
sed 's/^  epsilon=1.0d-4$/  epsilon=1.0d-6/' "$base/runs/g480_deep_1760820/effective.nml" > effective.nml
cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/g480_deep_1760820/effective.nml" |sed 's/^  epsilon=1.0d-4$/  epsilon=1.0d-6/')
grep -Fxq '  epsilon=1.0d-6' effective.nml
cp "$old/resume/effective.nml" resume/
cmp resume/effective.nml <(git -C "$repo" show "$rev:$ref/resume/effective.nml")
for prefix in '' resume/; do
    git -C "$repo" show "$rev:$ref/${prefix}run.log.gz" | gzip -dc > "${prefix}previous.log"
    cmp "${prefix}previous.log" "$old/${prefix}run.log"
done
mkdir resume/output_00001
ln -s "$old/output_00001/data_00001.h5" resume/output_00001/data_00001.h5
cp "$old/snapshot.sha256" resume/
git -C "$repo" show "$rev:provenance/tools/g480_id_pair.py" > audit.py
echo "Group 480 short DMO paired step 2. Both noutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000. No new snapshots or backups. 2 x 30465513 x 72 bytes particle diagnostics. 6 GiB allowance. free_bytes=$free $root/effective.nml $root/resume/effective.nml" > storage.txt
cat storage.txt effective.nml resume/effective.nml
sha256sum effective.nml previous.log job.sbatch revision.txt ramses_final3d storage.txt audit.py target.xyz resume/{snapshot.sha256,effective.nml,previous.log} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
grep -Fq 'Run completed' run.log
if grep -iq 'failed to converge' run.log; then touch FAILED; exit 1; fi
(
cd resume
srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
test "$(echo output_*)" = output_00001
test "$(echo output_00001/*)" = output_00001/data_00001.h5
if compgen -G 'backup_*' || compgen -G '*.h5'; then exit 1; fi
sha256sum -c --status snapshot.sha256
)
sha256sum -c --status inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IB audit.py
sha256sum inputs.sha256 run.log resume/run.log comparison.json G480_ID_TRACE_*.bin resume/G480_ID_TRACE_*.bin > artifacts.sha256
echo G480_PARTICLE_COMPARISON_ONLY > COMPLETE
