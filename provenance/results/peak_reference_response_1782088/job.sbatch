#!/bin/bash
#SBATCH --job-name=rar-ref-response
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_response_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
phase=$2
case "$phase" in initial|step) ;; *) exit 2;; esac
out=$base/analysis/peak_reference_response_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_response.sbatch")
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/runs/peak_ledger_qrun_1781290" main
ln -s "$base/runs/peak_ledger_qrun_1781331" tight
ln -s "$base/runs/astra_peak_dual_reference_1781562" dual
for name in peak_ledger_qrun_1780836 peak_reference_force_1781041 peak_reference_mask_1781526;do
    git -C "$repo" show "$rev:provenance/results/$name/summary.json" > "$name.json"
done
git -C "$repo" show "$rev:provenance/tools/peak_q_accuracy_check.py" > accuracy_check.py
cmp accuracy_check.py tight/accuracy_check.py
cmp main/calibrated.sha256 tight/calibrated.sha256
cmp main/effective.nml tight/effective.nml
for d in main tight dual;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256)
done
(cd main;sha256sum --strict --status -c calibrated.sha256)
if [[ $phase == step ]];then
    ln -s "$base/analysis/peak_reference_pair_1781302" pair
    grep -Fxq REFERENCE_PAIR_STEP_VERIFIED pair/COMPLETE
    grep -Fxq Q_ACCURACY_MEASURED tight/COMPLETE
    grep -Fxq REFERENCE_DUAL_MASK_STEP_VERIFIED dual/COMPLETE
    for d in main tight dual pair;do (cd "$d";sha256sum --strict --status -c artifacts.sha256);done
    sha256sum {main,tight,dual,pair}/artifacts.sha256 > final.sha256
fi
sha256sum {main,tight,dual}/inputs.sha256 {main,tight}/calibrated.sha256 > manifests.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB - "$phase" <<'PY'
from pathlib import Path
import hashlib,json,math,numpy as np,sys,subprocess
phase=sys.argv[1]
def get(path):return json.loads(Path(path).read_text())
def manifest(path):
    return {s.split()[1]:s.split()[0] for s in Path(path).read_text().splitlines()}
fields={k:v for k,v in manifest('main/calibrated.sha256').items() if k.startswith('ic')}
extra=manifest('dual/inputs.sha256')
assert len(fields)==63 and all(extra[k]==v for k,v in fields.items())
for lev in range(8,15):
    assert extra[f'ic{lev}/ic_pvar_00014']==fields[f'ic{lev}/ic_refmap']
def first(branch):
    raw=Path(branch+'/rank_0.log').read_text()
    tag='RAR_QUMOND_PUBLICATION_V1'
    p=raw.index(tag)
    lines=raw[p:].splitlines()
    values=[]
    for j,line in enumerate(lines):
        values+=line.replace(tag,'').split()
        if len(values)>=10:break
    assert len(values)==10
    block=raw[:p]+'\n'.join(lines[:j+1])+'\n'
    Path(branch+'.initial.log').write_text(block)
    return np.array(values,float)
pub=first('main')
np.testing.assert_allclose(pub,first('tight'),rtol=1e-12,atol=1e-25)
assert pub[0]==0 and pub[2]==47607589 and pub[-1]>0
pilot=get('peak_ledger_qrun_1780836.json')
uniform=get('peak_reference_force_1781041.json')
mask=get('peak_reference_mask_1781526.json')
a=float(Path('tight.initial.log').read_text().split('RAR_QUMOND_FRESH_V1')[1].split()[0])
# Run the existing audit on a frozen prefix. Supply only the observed start epoch.
Path('rank_0.log').symlink_to('tight.initial.log')
Path('summary.json').write_text(json.dumps(dict(initial_scale_factor=a)))
acc=json.loads(subprocess.check_output([sys.executable,'-IsB','accuracy_check.py']))
for key in ('level14','sphere_1458_pc'):
    x=acc[key]
    x['centred_rms_fraction']=x['tight_centred_rms_code']/x['tight_rms_code']
    x['centred_rms_delta_code']=x['tight_centred_rms_code']*x['centred_relative_l2']
assert acc['level14']['cells']==mask['common_cells']
scale=pub[-1]/pilot['rms_force'][0]
result=dict(phase=phase,shared_fields=len(fields),additional_maps=7,initial_a=a,
            volume_rms_code=pub[-1],zoom_rms_ratio=scale,parent_rms_ratio=uniform['qumond']['rms_ratio'],
            density_ratio=uniform['newton']['rms_ratio'],sensitivity=acc)
if phase=='step':
    u,v,w=[get(d+'/summary.json') for d in ('main','tight','dual')]
    pair=get('pair/summary.json')
    np.testing.assert_allclose(first('dual')[-1],pub[-1],rtol=5e-8,atol=0)
    assert u['leaves']==v['leaves']==w['leaves']==pub[2]
    assert u['stars']==u['sinks']==v['stars']==v['sinks']==0
    assert u['completed_steps']==v['completed_steps']==1
    for other in (v,w):
        np.testing.assert_allclose(other['rms_force'],u['rms_force'],rtol=5e-8,atol=0)
        np.testing.assert_allclose(other['gas_mass'],u['gas_mass'],rtol=1e-8,atol=0)
    np.testing.assert_allclose([v['final_gas_energy'],w['energy']],u['final_gas_energy'],rtol=1e-6,atol=0)
    np.testing.assert_allclose(w['mask_mass'],mask['q_tag_over_cosmic_gas'],rtol=1e-5,atol=0)
    result.update(pair=pair,dual=w,base=u,probe=v,dual_max_rms_relative_difference=float(np.max(abs(np.array(w['rms_force'])/u['rms_force']-1))),
                  dual_mask_relative_difference=w['mask_mass']/mask['q_tag_over_cosmic_gas']-1)
Path('response.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
PY
sha256sum --strict --status -c manifests.sha256
sha256sum job.sbatch revision.txt accuracy_check.py *.initial.log peak_*.json response.json manifests.sha256 > artifacts.sha256
if [[ $phase == step ]];then sha256sum final.sha256 >> artifacts.sha256;fi
echo "REFERENCE_RESPONSE_VERIFIED $phase" > COMPLETE
