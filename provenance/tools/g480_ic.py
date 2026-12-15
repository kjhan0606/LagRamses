"""NGC 1744 Group 480 one-fluid convergence ICs. No measured kinematics."""
import json
from pathlib import Path
import sys

import numpy as np
from dwarf_zoom_regions import geometry
from g973_ic import noise, level9
from lcdm_g434_enclosing import compare_noise, read_config
from lcdm_g434_trace_density import grid
from rar_dwarf_margin import audit
from rar_dwarf_parent_ic import stage, total_transfers, FIELDS


def main(last, mode, mapping, base8, base9):
    assert last in (11,12)
    ref = Path('provenance/results/ngc1744_regions_1758353/products')
    ids = np.load(ref/'parent_ids.npz')['g480_r5']
    assert len(ids)==2930 and ids.min()>=1 and ids.max()<=256**3
    cells = np.load(mapping,mmap_mode='r')[ids-1].astype(int)
    setup, shift, levels = geometry(cells,256,last)
    if last==12:
        assert setup==(ref/'g480_r5.ini').read_text()
        assert levels==json.loads((ref/'levels.json').read_text())['g480_r5']['levels']
    forecast = dict(shift=shift,levels=levels)
    work = Path('work')
    if mode=='prepare':
        # Recheck the parent transfers on the common modes before extending k.
        dense = Path('provenance/results/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat')
        stage(Path('comparison'),dense)
        c = read_config(Path('comparison/effective.conf'))
        Path('region.ini').write_text(setup)
        c['setup'].update(read_config(Path('region.ini'))['setup'])
        c['setup'].update(levelmin='8',levelmin_TF='8',levelmax=str(last))
        assert [c['setup'][k] for k in ('zstart','baryons','use_2LPT','boxlength')]==['49','no','no','25']
        c['cosmology']['transfer_file'] = str(dense.resolve())
        c['output']['filename'] = '../ics'
        for i in range(10,last+1):
            c['random'][f'seed[{i}]'] = str(20261103+i-8)
        k, transfers = total_transfers(dense,.0493017/.315)
        assert k[0]<=2*np.pi/25 and k[-1]>np.sqrt(3)*np.pi*2**last/25
        assert all(v.min()>0 for v in transfers)
        forecast['bytes'] = sum(12+8*l['noise_side']**3+
            9*(56+8*l['size'][2]+4*int(np.prod(l['size']))) for l in levels)
        assert forecast['bytes']<(16 if last==11 else 80)*2**30
        assert max(l['noise_side'] for l in levels)<=(1100 if last==11 else 1912)
        Path('forecast.json').write_text(json.dumps(forecast,indent=2)+'\n')
        np.savetxt('points.txt',(cells+.5)/256,fmt='%.12f')
        with (work/'music.conf').open('x') as f:
            c.write(f)
        return
    assert mode=='verify'
    report = audit(Path('.'),Path('points.txt'),8,last,49)
    assert report['points']==2930 and shift==report['shift_xyz']
    report['parent8'] = compare_noise(work/'wnoise_0008.bin',shift,base8,np.zeros(3,dtype=int))
    report['parent9'] = level9(cells,forecast,base9,work)
    for l,row in zip(levels,report['levels'],strict=True):
        i = l['level']
        noise(work/f'wnoise_{i:04d}.bin',l['noise_side'])
        directory = Path(f'ics/level_{i:03d}')
        mask = grid(directory/'ic_refmap',49,i)[0]
        row['marked'] = int(mask.sum(dtype=np.int64))
        row['rms'] = {}
        for name in FIELDS+['ic_refmap','ic_pvar_00001']:
            data,origin = grid(directory/name,49,i)
            np.testing.assert_array_equal(origin,l['origin'])
            assert list(data.shape[::-1])==l['size'] and np.isfinite(data).all()
            if name=='ic_pvar_00001':
                np.testing.assert_array_equal(mask,data)
            if name in FIELDS:
                row['rms'][name]=float(np.sqrt(np.mean(np.square(data),dtype=float)))
                assert row['rms'][name]>0
    Path('audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    assert report['parent8']['agrees_to_roundoff']
    assert report['parent9']['correlation']>.95 and abs(report['parent9']['displaced_x'])<.1
    assert all(r['uncovered']==0 for r in report['levels'])
    assert report['levels'][-1]['minimum_buffer_cells']>=4


if __name__=='__main__':
    main(int(sys.argv[1]),sys.argv[2],*map(Path,sys.argv[3:]))
