"""Set the first restart epoch and measure the tagged gas at the saved epoch."""
import argparse
import json
import math
from pathlib import Path
import re
import shutil

import h5py
import numpy as np

from peak_qpp_p3_epoch import particle_inventory


def estimated_checkpoint_bytes(first, baseline, model, reference_bytes):
    ratio = first['inventory_leaves'] / baseline['inventory_leaves']
    if model == 'l':
        ratio = max(ratio, first['initial_cdm'] / baseline['initial_cdm'])
    return math.ceil(reference_bytes * ratio)


def prepare(model, reference, partner, *, fixed_aexp=None):
    # Size the one planned dump using the measured leaves and particles at the
    # first step and a measured reference checkpoint size.
    first = json.loads(Path('initial.json').read_text())
    baseline = json.loads(Path('control.json').read_text())
    projected = estimated_checkpoint_bytes(first, baseline, model, reference.stat().st_size)
    free = shutil.disk_usage('.').free
    if free < 2 * projected + 4 * 1024**3:
        raise ValueError('Insufficient free space for checkpoint and growth allowance')
    deck = Path('effective.nml')
    text = deck.read_text()
    def change(key, old, new):
        nonlocal text
        text, count = re.subn(rf'(?m)^([ \t]*{key}=){re.escape(old)}$', rf'\g<1>{new}', text)
        if count != 1:
            raise ValueError(f'Unexpected initial setting for {key}')
    epoch = fixed_aexp
    periodic_steps = 1000000000
    if model == 'q' and fixed_aexp is None:
        periodic_steps = 160
        step_limit = 161
        change('foutput', '1000000000', str(periodic_steps))
    else:
        if fixed_aexp is None:
            epoch = json.loads(partner.read_text())['aexp']
        if not .01 < epoch < 1.:
            raise ValueError('Invalid matched epoch')
        step_limit = 512 if fixed_aexp is None else 1024
        output = format(epoch, '.17g')
        if model == 'q':
            if re.search(r'(?im)^\s*match_aout\s*=', text):
                raise ValueError('Unexpected QUMOND match_aout assignment')
            change('aout', '1.1', output + '\n match_aout=.true.')
        else:
            flags = re.findall(r'(?m)^\s*match_aout=(\S+)$', text)
            allowed = ('.false.',) if fixed_aexp is None else ('.false.', '.true.')
            if len(flags) != 1 or flags[0] not in allowed:
                raise ValueError('Unexpected LCDM match_aout assignment')
            change('match_aout', flags[0], '.true.')
            change('aout', '1.1', output)
    change('nstepmax', '1', str(step_limit))
    assignments = {line.strip() for line in text.splitlines()}
    required = {'noutput=1', 'fbackup=1000000000', 'tout=1.0d100', 'nrestart=0',
                'hydro=.true.', 'cosmo=.true.', 'use_fftw=.true.', 'metal=.true.',
                'cooling=.true.', 'agn=.true.', "radiation_transport='none'", 'dust_mass_enabled=.false.'}
    required.update((f'foutput={periodic_steps}', f'nstepmax={step_limit}',
                     'aout=1.1' if epoch is None else 'aout='+format(epoch,'.17g')))
    if epoch is not None:
        required.add('match_aout=.true.')
    if not required <= assignments:
        raise ValueError(f'Missing effective settings {required-assignments}')
    deck.write_text(text)
    return dict(namelist=str(deck.resolve()), model=model, matched_aexp=epoch,
                scheduled_aout=1.1 if epoch is None else epoch,
                periodic_steps=periodic_steps,
                expected_dumps=1, expected_backups=0, estimated_bytes=projected,
                reference_bytes=reference.stat().st_size, free_bytes=free)


def _leaf_blocks(snapshot, cap, slot):
    """Read global active octs, counting volume in integer finest-cell units."""
    header = snapshot['header'].attrs
    levelmin = header['levelmin'].item()
    if (header['ndim'].item() != 3 or header['ncoarse'].item() != 1
            or header['nboundary'].item() != 0 or not 1 <= levelmin <= cap
            or header['nlevelmax'].item() != cap):
        raise ValueError('Expected a three-dimensional periodic zoom box')
    # backup_hdf5 writes one global oct for each refined cell, with no
    # boundary replicas. Below levelmin there are no physical leaves.
    expected_octs = 8**(levelmin-1)
    covered = 0
    for level in range(levelmin, cap+1):
        key = f'level_{level}'
        mesh, gas = snapshot['amr'].get(key), snapshot['hydro'].get(key)
        if mesh is None and gas is None and expected_octs == 0:
            continue
        if (mesh is None or gas is None or expected_octs == 0
                or mesh.attrs['ngrid_total'].item() != expected_octs):
            raise ValueError(f'Unexpected active oct count or missing data at {key}')
        flags = mesh['son_flag']
        fields = [gas[f'uold_{i}'] for i in (1, 2, 3, 4, 5, 7, slot)]
        if (flags.shape != (8*expected_octs,) or flags.dtype.kind not in 'iu'
                or any(data.shape != flags.shape for data in fields)):
            raise ValueError(f'Misaligned AMR or gas arrays at {key}')
        expected_octs = 0
        for pos in range(0, len(flags), 262144):
            sl = slice(pos, pos+262144)
            sons = flags[sl]
            if np.any((sons != 0) & (sons != 1)):
                raise ValueError(f'Invalid refinement flag at {key}')
            refined = int(np.count_nonzero(sons))
            expected_octs += refined
            if refined < sons.size:
                covered += (sons.size - refined) << (3*(cap-level))
                leaf = sons == 0
                yield level, [data[sl][leaf] for data in fields]
    if covered != 1 << (3*cap) or expected_octs:
        raise ValueError('Incomplete leaf coverage at the finest allowed level')


def measure(path, model, cap, target=None, qumond_step=160, *, capture=False):
    if capture and (model != 'q' or qumond_step is not None or target is None or cap != 20):
        raise ValueError('Capture requires a fixed-epoch QUMOND zoom')
    info = path.with_name('info_'+path.stem.split('_')[-1]+'.txt')
    meta = dict(line.strip().split('=',1) for line in info.read_text().splitlines() if '=' in line)
    meta = {key.strip():value.strip() for key,value in meta.items()}
    if not (path.parent/'COMPLETE').is_file():
        raise ValueError('Incomplete checkpoint')
    slot = 19 if model=='q' else 18
    with h5py.File(path) as f:
        h = f['header'].attrs
        epoch = h['aexp'].item()
        step = h['nstep_coarse'].item()
        np.testing.assert_allclose(epoch,float(meta['aexp']),rtol=1e-12,atol=0)
        if target is not None:
            np.testing.assert_allclose(epoch,target,rtol=1e-11,atol=0)
        assert epoch > .01 and h['nlevelmax'].item() == cap and step > 0
        if model == 'q':
            assert step == h['qumond_source_generation'].item()
            if qumond_step is None:
                assert target is not None
            else:
                assert step == qumond_step
            if h['qumond_source_mode'].item() != (255 if capture else 127):
                raise ValueError('Unexpected QUMOND source mode')
            assert h['qumond_force_enabled'].item()==1
            assert h['qumond_particle_cloud_width'].item()==h['qumond_sink_cloud_width'].item()==2.**(1-cap)
        inv = particle_inventory(f)
        max_h = mass = gas_mass = 0.
        selected = leaves = 0
        unit_d = float(meta['unit_d'])
        assert unit_d > 0
        for level, fields in _leaf_blocks(f, cap, slot):
            density,px,py,pz,energy,hydrogen,tracer=fields
            if not np.all(np.isfinite(density) & (density>0)):
                raise ValueError('Invalid leaf density')
            thermal=energy-.5*(px**2+py**2+pz**2)/density
            if not np.all(np.isfinite(thermal) & (thermal>0)):
                raise ValueError('Invalid leaf internal energy')
            fraction=tracer/density
            if not np.all(np.isfinite(fraction)&(fraction>=-1e-7)&(fraction<=1+1e-7)):
                raise ValueError('Invalid gas tracer')
            if not np.all(np.isfinite(hydrogen)&(hydrogen>=0)&(hydrogen <= density*(1+1e-7))):
                raise ValueError('Invalid hydrogen density')
            tagged=fraction>.5
            if tagged.any():
                max_h=max(max_h,float(hydrogen[tagged].max())*unit_d/1.66e-24)
            selected+=int(tagged.sum())
            leaves+=density.size
            mass+=tracer.sum(dtype=float)/8**level
            gas_mass+=density.sum(dtype=float)/8**level
        assert selected>0 and max_h>0
    return dict(model=model,aexp=epoch,redshift=1/epoch-1,step=step,leaves=leaves,
                tagged_leaves=selected,tagged_mass_box=mass,gas_mass_box=gas_mass,
                peak_tagged_hydrogen_cm3=max_h,checkpoint_bytes=path.stat().st_size,**inv)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='mode',required=True)
    p=sub.add_parser('prepare')
    p.add_argument('model',choices=('q','l'))
    p.add_argument('reference',type=Path)
    p.add_argument('--partner',type=Path)
    p.add_argument('--fixed-aexp',type=float)
    p=sub.add_parser('measure')
    p.add_argument('model',choices=('q','l'))
    p.add_argument('snapshot',type=Path)
    p.add_argument('--cap',type=int,required=True)
    p.add_argument('--target',type=float)
    p.add_argument('--qumond-step',type=int)
    p.add_argument('--fixed-epoch',action='store_true')
    p.add_argument('--qumond-capture',action='store_true')
    args=parser.parse_args()
    if args.mode == 'measure':
        if args.fixed_epoch:
            if args.target is None or args.qumond_step is not None:
                parser.error("A fixed epoch requires a target and no prescribed step")
        elif args.qumond_step is None:
            args.qumond_step = 160
    record=(prepare(args.model,args.reference,args.partner,fixed_aexp=args.fixed_aexp) if args.mode=='prepare'
            else measure(args.snapshot,args.model,args.cap,args.target,args.qumond_step,
                         capture=args.qumond_capture))
    print(json.dumps(record,indent=2,allow_nan=False))
