"""LVHIS angular resolution only. Never parse spectra, velocities or image pixels."""
from pathlib import Path
from math import cos, radians, ceil, isfinite
from csv import DictReader, DictWriter
import sys

root = Path(sys.argv[1])
with open('provenance/results/lvhis_1759922/screen.csv') as f:
    table = list(DictReader(f))
rows = [r for r in table if r['overlap']=='0' and r['inc_deg'] and r['review']=='0']
assert len(table)==82 and len(rows)==len({r['id'] for r in rows})==46
out = []
for r in rows:
    num = int(r['id'])
    assert r['s4g_count']!='1'
    block = (root/f'LVHIS{num:03d}.na.mom0.fits.head').read_bytes()
    assert len(block)==2880 and block.startswith(b'SIMPLE  =')
    fields = {}
    for k in range(0,2880,80):
        card = block[k:k+80].decode('ascii')
        key = card[:8].strip()
        if key in ('BMAJ','BMIN','BUNIT'):
            assert key not in fields and card[8:10]=='= '
            fields[key] = card[10:].strip()
    assert 'BEAM' in fields['BUNIT'].upper()
    beam,minor = [3600*float(fields[key].split('/')[0]) for key in ('BMAJ','BMIN')]
    assert 0<minor<=beam and isfinite(beam)
    c = cos(radians(float(r['inc_deg'])))
    outer = int(r['rhi_arcsec'])
    assert c>0 and abs(outer*c/3-float(r['beam_max_arcsec']))<0.00051
    step = 16*ceil(beam/c/16)
    mids = [x for x in range(8,outer+1,16) if x>=2*step and x+step<=outer]
    out.append(dict(id=num,name=r['name'],inc_deg=r['inc_deg'],rhi=outer,
                    major=round(beam,4),minor=round(minor,4),deprojected=round(beam/c,4),
                    fixed_resolution=int(beam/c<=32),spacing=step,wide_count=len(mids),
                    wide_mids=' '.join(map(str,mids))))
with open('resolution.csv','x') as f:
    writer = DictWriter(f,fieldnames=out[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(out)
print('tested',len(out),'fixed',sum(r['fixed_resolution'] for r in out),
      'wide',sum(r['wide_count']>0 for r in out))
for r in out:
    if r['fixed_resolution'] or r['wide_count']:
        print(r)
