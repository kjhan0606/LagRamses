#!/bin/bash
#SBATCH --job-name=rar-popiii-identity-negative
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_identity_v2_negative_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_identity_v2_negative_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/g434_popiii_restart_control_1767030
new=$base/runs/g434_popiii_restart_control_1767070
oldbin=$base/builds/qumond_g434_fft_1764118/ramses_final3d
newbuild=$base/builds/g434_sink_popiii_1767069
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_identity_v2_negative.sbatch")
(cd "$new"; grep -Fxq ADAPTIVE_BIRTH_RESTART_REJECTED_WITH_ZERO_EXIT COMPLETE; sha256sum --strict --status -c inputs.sha256 checkpoint.sha256 artifacts.sha256)
(cd "$newbuild"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$old"; grep -Fxq ADAPTIVE_BIRTH_RESTART_REJECTED_WITH_ZERO_EXIT COMPLETE; sha256sum --strict --status -c inputs.sha256 checkpoint.sha256 artifacts.sha256)
oldh5=$old/continuous/output_00001/data_00001.h5
newh5=$new/continuous/output_00001/data_00001.h5
test -s "$oldh5" && test -s "$newh5"
if grep -aFq RAR_POPIII_V1 "$oldbin"; then exit 1; fi
grep -aFq RAR_POPIII_V1 "$newbuild/ramses_final3d"
out=$base/runs/g434_popiii_identity_v2_negative_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$oldbin" old_ramses
cp "$newbuild/ramses_final3d" new_ramses
ln -s "$new/ssp" ssp
for c in no_pop_reads_new v2_reads_v1; do
 mkdir -p "$c/output_00001"
 cp "$new/resume/effective.nml" "$c/effective.nml"
 # Disable birth-map selection only to reach identity comparison. These are
 # negative read tests, never a physically valid continuation.
 sed -i -e 's/^ rar_adaptive_birth=.true.$/ rar_adaptive_birth=.false./' \
        -e 's/^ rar_birth_level=4$/ rar_birth_level=0/' \
        -e 's/^ rar_birth_cut=0.5$/ rar_birth_cut=-1.0/' "$c/effective.nml"
 grep -Fxq ' rar_adaptive_birth=.false.' "$c/effective.nml"
 grep -Fxq ' rar_birth_level=0' "$c/effective.nml"
 grep -Fxq ' rar_birth_cut=-1.0' "$c/effective.nml"
done
ln -s "$newh5" no_pop_reads_new/output_00001/data_00001.h5
ln -s "$oldh5" v2_reads_v1/output_00001/data_00001.h5
printf '%s\n' "$revision" > revision.txt
printf 'Two read-only negative checkpoint identity tests: non-PopIII binary vs v2 and v2 binary vs v1. Birth-map admission disabled to reach identity read; no physical evolution. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9, no snapshots or backups.\n' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt old_ramses new_ramses */effective.nml "$oldh5" "$newh5" > inputs.sha256
/home/kjhan/miniconda3/bin/python - "$oldh5" "$newh5" <<'PY' > identity_summary.json
import h5py,json,numpy as np,sys
with h5py.File(sys.argv[1]) as old,h5py.File(sys.argv[2]) as new:
 a=np.asarray(old['particles']['stellar_source_model_values']);b=np.asarray(new['particles']['stellar_source_model_values'])
 n1=15+120+7+7+120*12
 n2=19+120+7+7+120*12
 if len(b)-len(a)!=n2-n1 or not np.array_equal(a[:-n1],b[:-n2]): raise ValueError('identity prefix or size mismatch')
 if not np.array_equal(a[-n1:-n1+5],np.array([14.,1.,120.,7.,12.])): raise ValueError('v1 header mismatch')
 if not np.array_equal(b[-n2:-n2+7],np.array([14.,2.,120.,7.,7.,120.,12.])): raise ValueError('v2 header mismatch')
 print(json.dumps({'v1_length':len(a),'v2_length':len(b),'v2_appended_length':n2,'v2_header':b[-n2:-n2+7].tolist(),'pre_popiii_prefix_preserved':True},indent=2))
PY
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
for c in no_pop_reads_new v2_reads_v1; do
 exe=old_ramses; [[ $c == v2_reads_v1 ]] && exe=new_ramses
 status=0
 (cd "$c"; srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "../$exe" effective.nml > run.log 2>&1) || status=$?
 printf '%s\n' "$status" > "$c/srun.status"
 test "$status" != 0
 grep -Fq 'ERROR: stellar source restart identity mismatch or invalid source input' "$c/run.log"
 if grep -Fq 'Run completed' "$c/run.log"; then exit 1; fi
done
sha256sum --strict --status -c inputs.sha256
test -z "$(find . -type d -name 'backup_*' -print -quit)"
test "$(find . -type d -name 'output_*' | wc -l)" = 2
sha256sum inputs.sha256 identity_summary.json */run.log */srun.status > artifacts.sha256
printf '%s\n' POPIII_IDENTITY_V2_MISMATCH_REJECTIONS_VERIFIED > COMPLETE
