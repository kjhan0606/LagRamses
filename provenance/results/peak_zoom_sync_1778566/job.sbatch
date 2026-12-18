#!/bin/bash
#SBATCH --job-name=rar-l14-sync
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_sync_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_sync_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_sync.sbatch")
case $2 in
    early) q=$base/runs/peak_dual_series_1776625; marker=DUAL_SERIES_VERIFIED; step=8; dump=00001 ;;
    segment) q=$base/runs/peak_dual_segment_1777535; marker=DUAL_L14_SEGMENT_VERIFIED; step=160; dump=00002 ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_zoom_sync_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$q"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256 full.sha256)
grep -Eq '^ *slope_type=1$' "$q/effective.nml"
git -C "$repo" show "$rev:provenance/results/peak_zoom_lepoch_1776871/effective.nml" > early.nml
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/effective.nml" > pilot.nml
sha256sum job.sbatch revision.txt pilot.nml early.nml "$q"/{summary.json,effective.nml,artifacts.sha256,full.sha256} > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$q" "$step" "$dump" <<'PY'
import json,sys,h5py,math
from pathlib import Path
root,step,dump=Path(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
s=json.loads((root/'summary.json').read_text())
assert s['checkpoint_step']==step
file=root/f'output_{dump}/data_{dump}.h5'
assert file.stat().st_size==s['checkpoint']['bytes']
with h5py.File(file) as f:
    h=f['header'].attrs
    assert h['nstep_coarse'].item()==h['qumond_source_generation'].item()==step
    assert h['qumond_source_mode'].item()==63 and h['qumond_birth_level'].item()==14
    a=float(h['aexp'].item())
reported=s['aexp'][7] if step==8 else s['aexp']
assert math.isclose(a,reported,rel_tol=1e-11)
template=Path('pilot.nml').read_text()
if step==8:
    limit,steps,target='0.0009',16,format(a,'.16g')
else:
    assert .01007596192292711<a<.02
    assert len(s['epochs'])==153 and s['epochs'][-2]==reported<s['epochs'][-1]
    limit,steps,target='0.0025',160,repr(a)
for src,dst in [('nstepmax=1',f'nstepmax={steps}\n  aexp_step_limit={limit}'),
                ('slope_type=2','slope_type=1'),
                ('aout=1.1',f'match_aout=.true.\n  aout={target}')]:
    assert template.count('  '+src+'\n')==1
    template=template.replace('  '+src+'\n','  '+dst+'\n')
Path('candidate.nml').write_text(template)
Path('epoch.txt').write_text(target+'\n')
Path('summary.json').write_text(json.dumps(dict(step=step,snapshot=str(file),header=a,inventory=reported,
    target=float(target),redshift=1/float(target)-1),indent=2,allow_nan=False)+'\n')
PY
if [[ $step == 8 ]]; then cmp early.nml candidate.nml; fi
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 candidate.nml epoch.txt summary.json > artifacts.sha256
echo "LCDM_TARGET_VERIFIED $step" > COMPLETE
