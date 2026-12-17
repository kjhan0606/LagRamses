#!/bin/bash
#SBATCH --job-name=rar-popiii-identity
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_identity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_identity_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_popiii_identity_compare.sbatch")
pop=$base/runs/g434_popiii_restart_control_1766951
q=$base/runs/qumond_g434_sources_1765622
pfile=$pop/continuous/output_00001/data_00001.h5
qfile=$q/output_00003/data_00003.h5
test -s "$pfile" && test -s "$qfile"
grep -aFq RAR_POPIII_V1 "$pop/ramses_final3d"
if grep -aFq RAR_POPIII_V1 "$q/ramses_final3d"; then exit 1; fi
out=$base/runs/g434_popiii_identity_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf 'Read two existing HDF5 source identity arrays and executable markers. No simulation, snapshots, backups or mutation of inputs.\n' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt "$pop/ramses_final3d" "$q/ramses_final3d" "$pop/ssp/history.nml" "$q/ssp/history.nml" > inputs.sha256
/home/kjhan/miniconda3/bin/python - "$pfile" "$qfile" <<'PY' > summary.json
import sys,h5py,hashlib,json,numpy as np
paths=sys.argv[1:];result=[]
for path in paths:
 with h5py.File(path,'r') as f:
  ds=f['particles']['stellar_source_model_values']
  if ds.ndim!=1: raise ValueError('unexpected identity shape')
  digest=hashlib.sha256()
  for start in range(0,len(ds),131072):
   data=np.asarray(ds[start:start+131072],dtype='<f8')
   if not np.isfinite(data).all(): raise ValueError('nonfinite identity')
   digest.update(data.tobytes())
  result.append({'path':path,'entries':len(ds),'sha256_little_endian_float64':digest.hexdigest()})
if result[0]['entries']!=result[1]['entries'] or result[0]['sha256_little_endian_float64']!=result[1]['sha256_little_endian_float64']:
 raise ValueError('stored identities differ; do not assert the observed collision')
print(json.dumps({'popiii_enabled_vs_disabled_same_identity':True,'snapshots':result,
                  'limitation':'Identity equality does not establish overall checkpoint or binary compatibility.'},indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json > artifacts.sha256
printf '%s\n' POPIII_CHECKPOINT_IDENTITY_COLLISION_OBSERVED > COMPLETE
