#!/bin/bash
#SBATCH --job-name=rar-retry-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_pair_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
mode=$2
[[ $mode == prefix || $mode == final ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_retry_pair.sbatch")
out=$base/analysis/peak_retry_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev $mode" > revision.txt
git -C "$repo" show "$rev:provenance/results/peak_parent_heat_1774297/matched.tsv" > baseline.tsv
for name in replay half;do
    src=$base/runs/peak_retry_${name}_b1774790
    grep -Fxq "$name" "$src/mode.txt"
    if [[ $mode == final ]];then
        (cd "$src";grep -Fxq RETRY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 ranks.sha256)
    fi
    cp "$src/jobid.txt" "$name.id"
    cp "$src/inputs.sha256" "$name.inputs"
    grep -E '  (ramses_final3d|ic8/|ssp/|tests/)' "$name.inputs" > "$name.shared"
    cp "$src/rank_0.log" "$name.log"
done
grep -Fxq 1774871 replay.id
grep -Fxq 1774873 half.id
cmp replay.shared half.shared
cp "$src"/tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py .
(cd "$src";grep '  tests/' inputs.sha256 | sha256sum --strict --status -c -)
sha256sum *.log *.py *.id *.inputs baseline.tsv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - "$mode" <<'PY' > comparison.json
from pathlib import Path
import re,sys,json
import numpy as np
from check_qumond_cosmo_step import records
final=sys.argv[1]=='final'
logs=[Path(k+'.log').read_text() for k in ('replay','half')]
starts=[list(re.finditer(r'RAR_QUMOND_EVOLVE_BEGIN_V1\s+(\d+)\s',s)) for s in logs]
n=310 if final else min(310,len(starts[0])-1,(len(starts[1])-1)//2)
assert n>0
baseline=np.loadtxt('baseline.tsv')[:n]
report=dict(common_steps=n,mode=sys.argv[1],last_common_a=baseline[-1,0])
matched=[]
at_target=[]
for idx,(s,events) in enumerate(zip(logs,starts)):
    stride=idx+1
    m=n*stride
    if not final:
        assert int(events[m][1])==m
        s=s[:events[m].start()]
    count=m+int(final)
    t=records(s,'RAR_QUMOND_EVOLVE_END_V1',5)
    g=records(re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',s),'RAR_GLOBAL_INVENTORY_V1after_native_birth',33)
    p=records(s,'RAR_QUMOND_PUBLICATION_V1',10)
    f=p[np.r_[np.diff(p[:,0])!=0,True]]
    for a in (t,g,f):
        np.testing.assert_array_equal(a[:,0],np.arange(count))
        assert np.isfinite(a).all()
    np.testing.assert_array_equal(f[:,1],t[:,2])
    np.testing.assert_allclose(t[:,3],.085/stride,rtol=1e-12,atol=0)
    assert (g[:,21]==256**3).all() and not g[:,22:].any()
    assert (f[:,9]>0).all() and (g[:,7]>0).all() and (np.diff(g[:,1])>0).all()
    d=np.column_stack((g[:,1],f[:,9],g[:,7]))
    pair=d[stride-1:m:stride]
    ref=baseline[:,[0,1+4*idx,2+4*idx]]
    np.testing.assert_allclose(pair[:,0],ref[:,0],rtol=0,atol=5e-13)
    np.testing.assert_allclose(pair[:,1:],ref[:,1:],rtol=1e-10,atol=0)
    item=dict(max_rel_force_energy_error_vs_original=np.max(abs(pair[:,1:]/ref[:,1:]-1),axis=0).tolist())
    matched.append(pair)
    if final:
        assert d[-2,0]<.02<=d[-1,0]
        w=(.02-d[-2,0])/(d[-1,0]-d[-2,0])
        est=d[-2,1:]+w*(d[-1,1:]-d[-2,1:])
        at_target.append(est)
        item.update(last_two_a_force_energy=d[-2:].tolist(),linear_weight=w,estimated_force_energy_z49=est.tolist())
    report[('full','half')[idx]]=item
delta=matched[1][:,1:]/matched[0][:,1:]-1
report['last_common_relative_force_energy_change']=delta[-1].tolist()
if final:
    report['interpolated_relative_force_energy_change_z49']=(at_target[1]/at_target[0]-1).tolist()
np.savetxt('paired.tsv',np.column_stack((matched[0],matched[1][:,1:],delta)),header='a full_force full_energy half_force half_energy relative_force_change relative_energy_change')
print(json.dumps(report,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch *.id *.inputs paired.tsv comparison.json > artifacts.sha256
echo "PAIRED_$mode" > COMPLETE
