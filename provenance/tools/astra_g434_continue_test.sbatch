#!/bin/bash
#SBATCH --job-name=rar-g434-cont-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_continue_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_continue_test_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_g434_continue_test.sbatch")
out=$base/analysis/astra_g434_continue_test_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/astra_g434_continue_check.py" > check.py
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py |tar xf -
for j in 1765622 1765639;do
    (cd "$base/runs/qumond_g434_sources_$j";sha256sum --strict --status -c checkpoint.sha256 artifacts.sha256)
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import check as c
slow=c.forecast(.0157,.01574,[1814.]*8,1814.,42*3600)
fast=c.forecast(.0198,.01984,[1814.]*8,1900.,40*3600)
assert fast['allowed'] and not slow['allowed']
assert c.bounded_steps([1814.]*8,1900.,40*3600)==35
assert c.bounded_steps([1814.]*8,1900.,3*3600)==0
assert c.bounded_steps([400.]*8,300.,42*3600)==48
deck=c.make_deck((c.PARENT/'effective.nml').read_text(),6,250)
assert ' nrestart=6\n' in deck and ' nstepmax=410\n' in deck and ' aout=0.020\n' in deck
def reject(fn):
    try:
        fn()
    except AssertionError:
        return
    raise AssertionError('invalid case passed')
segment=c.make_deck((c.PARENT/'effective.nml').read_text(),6,250,35)
assert ' nstepmax=285\n' in segment and ' foutput=285\n' in segment
assert ' aout=0.020\n' in segment and ' fbackup=1000000000\n' in segment
reject(lambda:c.make_deck(deck,6,250))
reject(lambda:c.forecast(.020,.021,[1700.]*8,1700.,150000.))
reject(lambda:c.place('0 host\n'*16))
# Model the two independent preflight receipts using the live deck.
for d in map(Path,['pre','repeat']):
    d.mkdir()
    fake=dict(final_scale_factor=.0157,final_coarse_step=250,index=6)
    step=dict(completed_steps=1,final_coarse_step=251,stars=0,sinks=0,final_leaves=100,
              final_scale_factor=.01574,timesteps=[.085],gas_mass=1.,final_gas_energy=1.,rms_force=[1.])
    placement=[f'{i} host{d.name}' for i in range(16)]
    c.save(d/'summary.json',step)
    c.save(d/'reference.json',fake)
    c.save(d/'recovery.json',dict(reference=fake,step=step,placement=placement,status='one_synchronous_step_only'))
    (d/'restart_id').write_text('00006')
    (d/'placement.txt').write_text('\n'.join(placement)+'\n')
    (d/'effective.nml').write_text(deck.replace('nstepmax=410','nstepmax=251').replace('foutput=410','foutput=1000000000').replace('aout=0.020','aout=1.1'))
c.prepare(Path('pre'),Path('repeat'),1900,40*3600)
plan=c.load('timing.json')
assert 1<=plan['segment_steps']<=35 and plan['max_step']==250+plan['segment_steps']
assert f" foutput={plan['max_step']}\n" in Path('effective.nml').read_text()
src=c.BASE/'runs/qumond_g434_sources_1765622'
dst=c.BASE/'runs/qumond_g434_sources_1765639'
assert len(c.place((dst/'placement.txt').read_text()))==16
ref=c.load(src/'summary.json')
summary=c.load(dst/'summary.json')
ref.update(star_mass=0.,sink_mass=0.)
assert ref['stars']==ref['sinks']==0
result=c.validate(src/'output_00004/data_00004.h5',dst/'output_00005/data_00005.h5',dst,ref,summary,.015,thermal=False)
assert result['target_reached']
segment=c.validate(src/'output_00004/data_00004.h5',dst/'output_00005/data_00005.h5',dst,ref,summary,.020,thermal=False,stop=195)
assert not segment['target_reached']
try:
    c.validate(src/'output_00004/data_00004.h5',dst/'output_00005/data_00005.h5',dst,ref,summary,.020,thermal=False,stop=196)
except AssertionError as exc:
    assert str(exc)=='neither target nor segment boundary'
else:
    raise AssertionError('early stop passed')
ref['index']=4
prefix=c.snapshot(dst,ref,5,.020,thermal=False)
assert prefix['last']==195 and not prefix['target_reached']
c.save('result.json',dict(prefix=prefix,archived_endpoint=result,simulated_segment_boundary=segment,slow=slow,fast=fast))
PY
sha256sum job.sbatch revision.txt check.py result.json > artifacts.sha256
echo ARCHIVE_AND_SYNTHETIC_CHECKS_ONLY > COMPLETE
