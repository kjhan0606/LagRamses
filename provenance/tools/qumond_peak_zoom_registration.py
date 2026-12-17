"""Check phase registration of a new QUMOND peak-centred MUSIC hierarchy."""
import argparse
from configparser import ConfigParser
from contextlib import ExitStack
import json
from pathlib import Path
import re
import struct

import numpy as np
from scipy.fft import rfftn

from lcdm_g434_music_replay import open_field,read_plane
from qumond_parent_spectra import BOX,N,correlations,lattice

FIELDS=('ic_deltab','ic_velbx','ic_velby','ic_velbz')
H=.6736
RADIUS=6


def shift(log):
    rows=re.findall(r'Domain will be shifted by \((-?\d+),\s*(-?\d+),\s*(-?\d+)\)',log.read_text())
    if len(rows)!=1:
        raise ValueError('Expected one registered MUSIC coordinate shift')
    return np.asarray(rows[0],dtype=int)


def cube(path):
    with ExitStack() as stack:
        stream,header,shape=open_field(stack,path)
        fields=np.empty(shape[::-1],dtype=np.float32)
        for plane in fields:
            plane[:]=read_plane(stream,shape[0]*shape[1],path).reshape(shape[1],shape[0])
    return fields,struct.unpack('<3i9f',header)


def white(path):
    with path.open('rb') as stream:
        if not np.array_equal(np.fromfile(stream,'<i4',3),[N]*3):
            raise ValueError('Wrong parent white noise extent')
        field=np.fromfile(stream,'<f8')
    if field.size!=N**3 or not np.isfinite(field).all():
        raise ValueError('Invalid white noise')
    return field.reshape(N,N,N)


def prepare(root,old,lcdm,peak):
    original=shift(old/'zoom/music.log')
    primary=json.loads(peak.read_text())['candidates'][0]
    target=np.asarray(primary['nearest_initial_peak'],dtype=int)
    if primary['final_rank']!=1 or primary['nearest_initial_rank']!=1:
        raise ValueError('The registered peak is not the original highest-density candidate')
    # The archived compact parent noise was stored after the old MUSIC shift.
    # Recover its unshifted coordinate representation for a new file-based anchor.
    cached=white(lcdm/'g434/wnoise_0008.bin')
    anchor=np.roll(cached,-original,axis=(0,1,2))
    with (root/'phase_anchor.bin').open('xb') as stream:
        np.array([N]*3,dtype='<i4').tofile(stream)
        anchor.tofile(stream)
    centre=((target+.5-original)%N)/N
    config=ConfigParser(interpolation=None)
    config.optionxform=str
    with (old/'zoom/g434/music.conf').open() as stream:
        config.read_file(stream)
    levelmax=10
    config['setup']['levelmax']=str(levelmax)
    config['setup']['region_ellipsoid_center']=', '.join(f'{x:.17g}' for x in centre)
    matrix=np.eye(3)*(N/RADIUS)**2
    for i,row in enumerate(matrix):
        config['setup'][f'region_ellipsoid_matrix[{i}]']=', '.join(f'{x:.17g}' for x in row)
    config['random']['restart']='no'
    config['random']['seed[8]']='../../phase_anchor.bin'
    for lev in range(levelmax+1,13):
        config['random'].pop(f'seed[{lev}]',None)
    work=root/'zoom/g434'
    work.mkdir(parents=True)
    with (work/'music.conf').open('x') as stream:
        config.write(stream)
    record=dict(old_shift_xyz=original.tolist(),initial_peak_old_xyz=target.tolist(),
                unshifted_peak_box=centre.tolist(),radius_parent_cells=RADIUS,
                diagnostic_levelmax=levelmax,anchor_shape=[N]*3)
    (root/'registration_input.json').write_text(json.dumps(record,indent=2)+'\n')


def verify(root,old,lcdm):
    registration=json.loads((root/'registration_input.json').read_text())
    old_shift=np.asarray(registration['old_shift_xyz'])
    new_shift=shift(root/'zoom/music.log')
    difference=new_shift-old_shift
    # Compare the actual generated base noise with the exact rolled anchor.
    before=white(lcdm/'g434/wnoise_0008.bin')
    after=white(root/'zoom/g434/wnoise_0008.bin')
    expected=np.roll(before,difference,axis=(0,1,2))
    noise_error=float(np.linalg.norm((after-expected).ravel())/np.linalg.norm(expected.ravel()))
    log=(root/'zoom/g434/music.conf_log.txt').read_text()
    for marker in ('Reading compact MUSIC white noise file','Input transfer table covers the nonzero Fourier modes'):
        if marker not in log:
            raise ValueError(f'Phase anchor or transfer coverage marker absent: {marker}')
    centre=(np.asarray(registration['unshifted_peak_box'])+new_shift/N)%1.
    mask,wave,k,weights=lattice(N,BOX)
    folder=root/'zoom/ics/level_008'
    ref=old/'unigrid/ics/level_008'
    refmap,header=cube(folder/'ic_refmap')
    if not np.all((refmap==0)|(refmap==1)):
        raise ValueError('Invalid refinement mask')
    # New region must contain the registered initial peak, in translated coordinates.
    peak_idx=np.floor(centre*N).astype(int)
    if refmap[tuple(peak_idx[::-1])]!=1:
        raise ValueError('The new level-8 mask misses the selected peak')
    measured={}
    for name in FIELDS:
        first,_=cube(ref/name)
        second,header=cube(folder/name)
        np.testing.assert_allclose(header[7:],[.01,.0493017,.9506983,67.36,.0493017],rtol=2e-6,atol=0.)
        expected=np.roll(first,difference[::-1],axis=(0,1,2))
        a=rfftn(second.astype(float),workers=2)[mask]/N**3
        b=rfftn(expected.astype(float),workers=2)[mask]/N**3
        low=k<16.
        far=refmap==0
        measured[name]=dict(all_modes=correlations(a,b,weights),
            low_k=correlations(a[low],b[low],weights[low]),
            outside_refinement_relative_rms=float(np.linalg.norm((second[far]-expected[far]).astype(float))/np.linalg.norm(expected[far].astype(float))))
    levels={}
    for lev in range(8,registration['diagnostic_levelmax']+1):
        m,h=cube(root/f'zoom/ics/level_{lev:03d}/ic_refmap')
        if not np.all((m==0)|(m==1)) or m.sum()==0:
            raise ValueError('Missing or nonbinary nested mask')
        # The GRAFIC lower corner and grid spacing locate the finest marked cells.
        local=np.floor((centre*(BOX/H)-np.array(h[4:7]))/h[3]+1.e-8).astype(int)
        if np.any(local<0) or np.any(local>=m.shape[::-1]) or m[tuple(local[::-1])]!=1:
            raise ValueError(f'Level {lev} mask misses the registered target')
        levels[lev]=dict(shape_xyz=list(m.shape[::-1]),marked_cells=int(m.sum()),peak_grid_cell=local.tolist())
    report=dict(**registration,new_shift_xyz=new_shift.tolist(),difference_xyz=difference.tolist(),
                shifted_peak_box=centre.tolist(),base_noise_relative_rms=noise_error,base_fields=measured,levels=levels)
    (root/'registration.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if max(item['low_k']['residual_over_second_rms'] for item in measured.values())>1.e-3:
        raise ValueError('Large-scale parent field changed when registering the new zoom')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('prepare','verify'))
    parser.add_argument('root',type=Path)
    parser.add_argument('old',type=Path)
    parser.add_argument('lcdm',type=Path)
    parser.add_argument('--peak',type=Path)
    args=parser.parse_args()
    if args.mode=='prepare':
        if args.peak is None:
            parser.error('prepare requires a parent peak receipt')
        prepare(args.root,args.old,args.lcdm,args.peak)
    else:
        verify(args.root,args.old,args.lcdm)
