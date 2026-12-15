"""Stage and audit a fresh two-fluid Group 1059 MUSIC diagnostic."""
import json
from pathlib import Path
import sys
import numpy as np
from lcdm_g434_enclosing import read_config, REGION_KEYS, compare_noise
from rar_dwarf_margin import audit
from lcdm_g434_trace_density import grid, traced


def prepare(last, work='g1059'):
    c = read_config(Path('reference.conf'))
    region = read_config(Path('region.ini'))['setup']
    assert set(region)==REGION_KEYS and region['region']=='ellipsoid'
    assert last in (11,12)
    c['setup'].update(region)
    assert [c['setup'][k] for k in ('boxlength','levelmin','levelmax','zstart','baryons')]==['25','8','12','99','yes']
    c['setup']['levelmax'] = str(last)
    if last==11:
        del c['random']['seed[12]']
    assert c['random'].pop('restart')=='yes'
    assert c['output']['filename']=='../ics'
    assert c['cosmology']['transfer_file']=='../200/transfer_z99.dat'
    table = np.loadtxt('200/transfer_z99.dat')
    assert np.isfinite(table).all() and table[-1,0]>np.sqrt(3)*np.pi*2**last/25
    with open(Path(work)/'music.conf','x') as f:
        c.write(f)


def verify(reference,last, work='g1059', count=810):
    report = audit(Path('.'),Path('points.txt'),8,last,99)
    assert report['points']==count
    shift = np.array(report['shift_xyz'])
    report['noise'] = compare_noise(Path(work)/'wnoise_0008.bin',shift,reference,np.array([-50,119,10]))
    report['fields'] = []
    for level in range(8,last+1):
        root = Path(f'ics/level_{level:03d}')
        mask,origin = grid(root/'ic_refmap',99,level)
        for name in 'deltab poscx poscy poscz velbx velby velbz velcx velcy velcz pvar_00001'.split():
            field,offset = grid(root/f'ic_{name}',99,level)
            assert np.array_equal(offset,origin) and field.shape==mask.shape
            assert np.isfinite(field).all()
            if name=='deltab':
                report['fields'].append(dict(level=level,shape=list(mask.shape),
                    minimum=float(field.min()),nonpositive_selected=int(((field<=-1)&(mask==1)).sum())))
                if level==last and not report['levels'][-1]['uncovered']:
                    cells = (np.floor(np.loadtxt('points.txt')*256).astype(int)+shift)%256
                    values = traced(mask,field,origin,cells,width=2**(last-8))
                    report['traced_nonpositive'] = int((values<=-1).sum())
    Path('audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    assert report['noise']['agrees_to_roundoff']
    assert all(not r['uncovered'] for r in report['levels'])
    assert report['levels'][-1]['minimum_buffer_cells']>=4


if __name__ == '__main__':
    if sys.argv[1]=='prepare':
        prepare(int(sys.argv[2]))
    else:
        verify(Path(sys.argv[1]),int(sys.argv[2]))
