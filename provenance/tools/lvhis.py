"""Velocity-blind comparison with previous survey positions and the IRSA S4G catalogue."""
import csv
import math
from pathlib import Path
import sys
from astropy.coordinates import SkyCoord
from astropy import units as u

root = Path('provenance/results')

def read(path,n):
    with open(path) as f:
        cat = list(csv.DictReader(f))
    assert len(cat)==n
    return cat

def coords(cat,a,b,ra=u.deg):
    return SkyCoord([x[a] for x in cat],[x[b] for x in cat],unit=(ra,u.deg))

lv = read(root/'lvhis_inputs/positions.csv',87)[:82]
ell = read(root/'lvhis_inputs/ellipse.csv',82)
ref = read(root/'rar_feature_sample_20261203/centres.csv',216)
mh = read(root/'mhongoose_centres/geometry.csv',16)
ir = read(sys.argv[1],2352)
prior = coords(ref,'ra_deg','dec_deg')
survey = coords(mh,'survey_ra','survey_dec',u.hourangle)
ring = coords(mh,'centre_ra','centre_dec',u.hourangle)
stars = coords(ir,'ra','dec')
records = []
for x,e,c in zip(lv,ell,coords(lv,'ra','dec')):
    assert x['id']==e['id']
    sep = c.separation(prior).arcsec
    near = ref[sep.argmin()]
    md = c.separation(survey).arcsec
    md = md.clip(max=c.separation(ring).arcsec)
    sd = c.separation(stars).arcsec
    assert all(math.isfinite(t) for t in (sep.min(),md.min(),sd.min()))
    overlap = min(sep.min(),md.min())<=120
    if x['id'] in ('1','5','56','80','82'):
        assert overlap,x
    beam = ''
    if e['inc_deg']:
        beam = round(float(e['rhi_arcsec'])*math.cos(math.radians(float(e['inc_deg'])))/3,3)
    count = int((sd<=120).sum())
    records.append({**x,**e,'beam_max_arcsec':beam,
                    'prior_catalogue':near['catalogue'],'prior_name':near['name'],
                    'prior_sep_arcsec':round(sep.min(),3),'mh_name':mh[md.argmin()]['galaxy'],
                    'mh_sep_arcsec':round(md.min(),3),'overlap':int(overlap),
                    's4g_count':count,'s4g_nearest':ir[sd.argmin()]['object'],
                    's4g_sep_arcsec':round(sd.min(),3),
                    'review':int(not overlap and bool(beam) and count==1)})
records.sort(key=lambda row: (row['review'],row['beam_max_arcsec'] or 0),reverse=True)
with open('screen.csv','x') as f:
    w = csv.DictWriter(f,records[0],lineterminator='\n')
    w.writeheader()
    w.writerows(records)
for flag in ('overlap','review'):
    print(flag,sum(r[flag] for r in records))
print('outside with geometry',sum(not r['overlap'] and bool(r['inc_deg']) for r in records))
for r in records:
    if r['review']:
        print(r['name'],r['s4g_nearest'],r['s4g_sep_arcsec'],r['inc_deg'],r['beam_max_arcsec'])
