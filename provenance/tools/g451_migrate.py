"""Create a restart copy for a measured G451 epoch. No evolution or submission."""
from dataclasses import replace
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from g451_repack import ZOOM, check_schema, repartition, source_record, verify_source
from zoom_epoch import measure
from zoom_resume import prepare


def load(path):
    return json.loads(path.read_text())


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def checkpoint(directory, index):
    name = f'{index:05d}'
    assert (directory/'COMPLETE').read_text().strip() == name
    data = directory/f'data_{name}.h5'
    info = (directory/f'info_{name}.txt').read_text()
    header = {a.strip(): b.strip() for a,b in
              (row.split('=',1) for row in info.splitlines() if '=' in row)}
    with h5py.File(data,'r') as src:
        h = src['header'].attrs
        for key, attr in (('ncpu','ncpu'),('levelmin','levelmin'),('levelmax','nlevelmax'),
                          ('nstep_coarse','nstep_coarse'),('ngridmax','ngridmax')):
            assert int(header[key]) == h[attr].item(), key
        np.testing.assert_allclose(h['aexp'].item(),float(header['aexp']),rtol=1.e-12,atol=0)
    return data


def describe(data, model, state):
    assert state['model']==model and data.stat().st_size==state['checkpoint_bytes']
    with h5py.File(data,'r') as src:
        h=src['header'].attrs
        n=int(h['ncpu'].item())
        assert h['nstep_coarse'].item()==state['step'] and h['aexp'].item()==state['aexp']
        assert h['nvar'].item()==(19 if model=='q' else 18)
        levels=sorted(int(k.split('_')[1]) for k in src['amr'])
        assert levels==list(range(1,levels[-1]+1)) and 8<=levels[-1]<=20
        assert src['particles'].attrs['npart_total'].item()==state['particles']
        spec=replace(ZOOM[model],levels=range(1,levels[-1]+1))
        # These continuations start before first light. A stellar checkpoint
        # must go through the live particle and sink checks instead.
        if state['particles']!=spec.cdm or any(state[k] for k in ('sinks','active_stars','cumulative_births')):
            raise ValueError('Changed particle population in the pre-stellar zoom')
        check_schema(src,model,n,state['step'],spec)
        source_record(src,model,spec,n)
    return n,spec


def validate_totals(state, measured):
    assert set(state)==set(measured)
    errors={}
    for k, val in state.items():
        if k=='checkpoint_bytes':
            continue
        if k in ('gas_mass_box','tagged_mass_box'):
            assert val>0 and measured[k]>0
            errors[k]=abs(measured[k]/val-1)
            np.testing.assert_allclose(measured[k],val,rtol=1e-12,atol=0)
        else:
            assert val == measured[k], (k,val,measured[k])
    return errors


def limits(deck, model):
    settings={s.strip() for s in deck.splitlines()}
    spec=ZOOM[model]
    require={'levelmin=8','levelmax=20',f'ngridtot={spec.grids}',f'nparttot={spec.particles}',
             'ngridmax_auto=.false.','npartmax_auto=.false.','nsubcycle=13*1',
             'cosmo=.true.','hydro=.true.','pic=.true.','poisson=.true.','use_fftw=.true.',
             'metal=.true.','cooling=.true.','haardt_madau=.true.','agn=.true.',
             'sink_AGN=.true.','smbh=.true.','create_sinks=.true.','dust_mass_enabled=.false.',
             'rt=.false.',"radiation_transport='none'",'n_star=1.0','eps_star=0.01',
             'abort_on_mg_nonconvergence=.true.','maxiter_fine=100','noutput=1',
             'foutput=1000000000','fbackup=1000000000','tout=1.0d100','match_aout=.true.'}
    assert require<=settings, sorted(require-settings)
    assert "feedback_mode='channel_resolved'" in deck and 'use_snii=.true.' in deck
    # The original LCDM deck sets explicit per-rank maxima. All scaled jobs
    # keep the total grid and particle budgets and let RAMSES divide them.
    updated=deck
    for key,old in (('ngridmax',5000000),('npartmax',32000000)):
        matches=re.findall(rf'(?m)^[ \t]*{key}=(\S+)$',deck)
        if model=='l':
            assert matches in ([str(old)],['0'])
            updated=updated.replace(f'{key}={matches[0]}\n',f'{key}=0\n')
            assert re.findall(rf'(?m)^[ \t]*{key}=(\S+)$',updated)==['0']
        else:
            assert matches in ([],['0'])
    return updated


def main(model,index,ranks,reuse):
    assert not sys.flags.optimize and model in ZOOM and index in (3,4,5)
    assert ranks in (32,64,128)
    parent=Path('parent').resolve(strict=True)
    original=Path('original')
    assert original.samefile(parent/f'output_{index:05d}')
    source=checkpoint(original,index)
    state=load(parent/'summary.json')
    old,spec=describe(source,model,state)
    assert old==({'q':16,'l':8}[model]) and ranks>old
    number=f'{index:05d}'
    target={3:None,4:1/40,5:1/30}[index]
    partner=Path('partner.json') if model=='l' else None
    policy=prepare(model,parent,partner,index,target)
    deck=Path('effective.nml')
    before=deck.read_text()
    Path('parent_ranks.nml').write_text(before)
    if index==4:
        control=Path('z39_control.nml').read_text()
        control=re.sub(r'(?m)^([ \t]*nstepmax=)\d+$',lambda m:m[1]+str(state['step']+512),control)
        assert control==before
    if index==3:
        assert model=='l' and Path('executed.nml').read_text()==before
    deck.write_text(limits(before,model))
    save(Path('policy.json'),policy)
    assert policy['start_step']==state['step'] and policy['start_aexp']==state['aexp']
    assert policy['scheduled_aout']==(target or load(partner)['aexp'])
    assert policy['noutput']==policy['expected_new_dumps']==1 and policy['expected_backups']==0
    if not reuse:
        repartition(model,old,state['step'],ranks,spec,number)
    out=Path('output_'+number)
    assert not out.samefile(original)
    copy=checkpoint(out,index)
    marker='POISSON_PHI_VALID'
    assert (original/marker).exists()==(out/marker).exists()
    if (out/marker).exists():
        assert (original/marker).read_bytes()==(out/marker).read_bytes()
    layout=load(Path('layout.json'))
    assert [layout[k] for k in ('model','step','original','ranks','bytes')]==[model,state['step'],old,ranks,copy.stat().st_size]
    assert max(layout['new_octs'])*2<layout['gridmax']==((spec.grids//ranks+63)//64)*64
    assert max(layout['new_particles'])*2<layout['partmax']==spec.particles//ranks
    with h5py.File(source,'r') as a, h5py.File(copy,'r') as b:
        check_schema(b,model,ranks,state['step'],spec)
        assert b['header'].attrs['ngridmax'].item()==layout['gridmax']
        assert verify_source(a,b,model,spec,old,ranks)==layout['source']
        np.testing.assert_array_equal(b['particles/npart_per_cpu'][:],layout['new_particles'])
        for k,v in layout['by_level'].items():
            np.testing.assert_array_equal(b['amr/level_'+k+'/ngrid_per_cpu'][:],v)
    measured=measure(copy,model,20,target=state['aexp'],qumond_step=state['step'])
    errors=validate_totals(state,measured)
    save(Path('measured.json'),measured)
    save(Path('migration.json'),dict(model=model,output=number,step=state['step'],redshift=state['redshift'],
         old_ranks=old,new_ranks=ranks,occupied_max=spec.levels[-1],relative_errors=errors,
         input_bytes=source.stat().st_size,copy_bytes=copy.stat().st_size,existing_copy=reuse,
         pre_stellar=True,poisson_marker=(out/marker).is_file(),evolution_run=False))


if __name__=='__main__':
    assert len(sys.argv)==5 and sys.argv[4] in ('new','reuse')
    main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]=='reuse')
