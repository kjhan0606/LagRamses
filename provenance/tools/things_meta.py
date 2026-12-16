"""Cross-match THINGS coordinates with previous survey footprints and S4G."""
from vla_angst_metadata import ROOT,read_csv,write_csv,position
from pathlib import Path
import numpy as np

meta = ROOT/'things_meta'
data = []
for line in (meta/'positions.tsv').read_text().splitlines():
    if not line.strip() or line.startswith('#'):
        continue
    fields = [s.strip() for s in line.split('\t')]
    if fields[0] in ('Name','','--------'):
        continue
    name,ra,dec,d = fields
    data.append(dict(name=' '.join(name.split()),ra=ra,dec=dec,distance_mpc=float(d)))
assert len(data)==len({p['name'] for p in data})==34
objects = position(data,'ra','dec',True)
stars = read_csv(meta/'irsa.csv')
assert len(stars)==2352
coords = position(stars,'ra','dec')
prior = []
for folder,table,label,ra,dec,sex in [
    ('rar_feature_sample_20261203','centres','name','ra_deg','dec_deg',False),
    ('lvhis_inputs','positions','name','ra','dec',False),
    ('halogas_1762090','screen','name','ra','dec',False),
    ('mhongoose_centres','geometry','galaxy','centre_ra','centre_dec',True),
    ('mhongoose_centres','geometry','galaxy','survey_ra','survey_dec',True),
    ('vla_angst_metadata','screen','name','ra','dec',True)]:
    tab = read_csv(ROOT/folder/(table+'.csv'))
    prior.append((position(tab,ra,dec,sex),[a.get('catalogue',folder.split('_')[0])+' '+a[label] for a in tab]))
result,geom = [],[]
for rec,obj in zip(data,objects):
    nearest = []
    for cat,labels in prior:
        sep = obj.separation(cat).arcsec
        i = np.argmin(sep)
        nearest.append((float(sep[i]),labels[i]))
    distance,old = min(nearest)
    offsets = obj.separation(coords).arcsec
    j = np.argmin(offsets)
    count = int((offsets<=120).sum())
    star = stars[j]
    if count==1:
        geom.append(star)
    result.append(dict(**rec,previous=old,separation_arcsec=distance,
                       s4g_count=count,s4g=star['object'] if count==1 else '',
                       offset_arcsec=offsets[j],candidate=int(count==1 and distance>120)))
write_csv(Path('screen.csv'),result)
write_csv(Path('geometry.csv'),geom)
