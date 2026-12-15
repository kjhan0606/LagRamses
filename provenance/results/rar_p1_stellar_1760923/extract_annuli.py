#!/usr/bin/env python3
"""Native-resolution THINGS moment map vs Leroy ring profiles, with mask scenarios."""
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

root=Path('/home/kjhan/BackUP/rar')
source=root/'data/things/NGC_7793_NA_MOM0_THINGS.FITS'
profile=root/'data/leroy2008/table7_vizier.tsv'
out=Path(sys.argv[1])
if out.exists(): raise SystemExit('refuse to overwrite')
with fits.open(source) as h:
    hdr=h[0].header.copy(); data=np.asarray(h[0].data,dtype=float).squeeze()
assert data.shape==(1024,1024) and hdr['BUNIT'].strip()=='JY/B*M/S' and hdr['OBJECT'].strip()=='NGC7793'
history='\n'.join(str(x) for x in hdr['HISTORY'])
m=re.search(r'AIPS\s+CLEAN BMAJ=\s*([0-9.E+-]+) BMIN=\s*([0-9.E+-]+) BPA=\s*([0-9.E+-]+)',history)
assert m and 'REMAG  /PIXVAL =  0.000E+00' in history
bmaj,bmin,bpa=map(float,m.groups()); bmaj*=3600; bmin*=3600
freq=float(hdr['RESTFREQ'])/1e9
column_per_moment=1.823e18*1.222e6/(freq**2*bmaj*bmin*1000)
wcs=WCS(hdr).celestial
ra=15*(23+57/60+49.7/3600); dec=-(32+35/60+27.9/3600)
cx,cy=wcs.world_to_pixel_values(ra,dec)
matrix=wcs.pixel_scale_matrix*3600
yy,xx=np.indices(data.shape,dtype=float); xx-=cx; yy-=cy
east=matrix[0,0]*xx+matrix[0,1]*yy; north=matrix[1,0]*xx+matrix[1,1]*yy
pa=math.radians(290); ci=math.cos(math.radians(50)); scale=3.61e3/206264.806247
major=east*math.sin(pa)+north*math.cos(pa); minor=(east*math.cos(pa)-north*math.sin(pa))/ci
radius=np.hypot(major,minor)*scale
major_sector=np.abs(major)>=.5*np.hypot(major,minor)
finite=np.isfinite(data); positive=finite & (data>0)
factor=column_per_moment*1.6735575e-24*(3.0856775814913673e18**2)/1.98847e33*1.36*ci
sigma=data*factor
lines=profile.read_text().splitlines(); i=next(i for i,l in enumerate(lines) if l.startswith('recno\tName\t'))
names=lines[i].split('\t')
cat=[dict(zip(names,(s.strip() for s in line.split('\t')))) for line in lines[i+3:] if line.strip() and not line.startswith('#')]
ler=[x for x in cat if x['Name']=='NGC 7793' and x['SigmaHI']]
assert len(ler)==38

def stats(sel,lo,hi):
    n=int(sel.sum()); pos=sel & positive; nf=int((sel & finite).sum()); npix=int(pos.sum())
    ideal=math.pi*(hi*hi-lo*lo)*ci/(scale**2*abs(np.linalg.det(matrix)))
    return [n,nf,npix,n/ideal if ideal else 0,
            float(np.where(sel & finite,sigma,0).sum()/n) if n else None,
            float(np.where(pos,sigma,0).sum()/n) if n else None,
            float(sigma[pos].mean()) if npix else None]

columns=['r_lo_kpc','r_hi_kpc','n_map','n_finite','n_positive','map_coverage_fraction','mean_signed_zero_filled','mean_positive_zero_filled','mean_positive_only']
out.mkdir(parents=True)
rows=[]
for x in ler:
    center=float(x['r'])*3.61/3.9; half=5*scale; lo=max(0,center-half); hi=center+half
    sel=(radius>=lo)&(radius<hi)
    row={'catalog_record':int(x['recno']),'radius_kpc':center,'leroy_hi_helium':float(x['SigmaHI']),'leroy_error':float(x['e_SigmaHI'])}
    for prefix,mask in [('full',sel),('major_sector',sel & major_sector)]:
        # Geometrical coverage is meaningful only for full annuli; sector is two thirds of an annulus in disk angle.
        values=stats(mask,lo,hi)
        if prefix=='major_sector': values[3]/=(2/3)
        row.update({prefix+'_'+k:v for k,v in zip(columns[2:],values)})
    rows.append(row)
with (out/'leroy_comparison.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
ann=[]
for j in range(120):
    lo=j*.1; hi=lo+.1; ann.append([lo,hi]+stats((radius>=lo)&(radius<hi),lo,hi))
with (out/'annuli.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(columns);wr.writerows(ann)
summary={'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'catalog_sha256':hashlib.sha256(profile.read_bytes()).hexdigest(),
         'beam_arcsec_from_rounded_history':[bmaj,bmin,bpa],'rest_frequency_GHz':freq,
         'conversion_hi_plus_helium_msun_pc2_per_map_unit':factor,'center_deg':[ra,dec],'center_pixel':[float(cx),float(cy)],
         'distance_Mpc':3.61,'inclination_deg':50,'pa_deg':290,'leroy_comparison_width_arcsec':10,
         'leroy_resolution_notice':'Native THINGS map is not convolved to the Leroy 400 pc resolution; ring radii are rounded in source.',
         'zero_mask_notice':'FITS history replaces blank pixels by zero; mean with zero filling and positive-only mean are scenarios, neither is a measured unbiased surface density.',
         'independence_notice':'Leroy HI profiles also use THINGS data; this is a processing comparison, not independent observational confirmation.',
         'pixel_scale_matrix_arcsec':matrix.tolist(),'input_geometry_source':'Trachternach 2008 THINGS selected center; Leroy et al. 2008 table 4 PA and inclination'}
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
