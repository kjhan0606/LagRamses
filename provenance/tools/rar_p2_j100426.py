"""Imaging-only conditional forces for the additional DR1 source with flag 4."""
from pathlib import Path
import csv
import os
import xml.etree.ElementTree as ET
import numpy as np
import rar_paper2_wallaby_sps as sps
import rar_paper2_wallaby_force as force

root=Path('provenance/results')
name='WALLABY J100426-282638'
def one(path):
    row,=[v for v in force.read(root/path) if v['name']==name]
    assert row['team_release']=='Hydra TR2'
    return row

m=one('rar_p2_wallaby_audit_1768732/map_audit.csv')
hi=root/'rar_p2_wallaby_hi_radial_1769213'
s=one(hi/'hi_summary.csv')
assert s['optical_provisional_pass']==s['all_variants_supported_six_beams']=='1'
assert float(s['qflag'])==4 and s['supported_variants']=='7'
beam=float(m['beam_major_arcsec'])
rad=float(s['minimum_supported_diameter_beams'])*beam/2
assert int(rad/beam)==5 and abs(rad-160.52244440797512)<1e-8
xml=ET.parse(root/'rar_p2_j100426_foreground/dust.xml').getroot()
assert xml.attrib['status']=='ok'
dust,=[v.find('statistics') for v in xml.findall('result') if v.findtext('desc').strip()=='E(B-V) Reddening']
np.testing.assert_allclose(list(map(float,dust.findtext('refCoordinate').split()[:2])),
                           [float(m[k]) for k in ('ra','dec')],atol=5e-6,rtol=0)
def save(path,row):
    with path.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(row),lineterminator='\n')
        w.writeheader()
        w.writerow(row)
    return path
ebv=save(Path('reddening.csv'),dict(name=name,status='retrieved',
    ebv_sfd_center=float(dust.findtext('refPixelValueSFD').split()[0]),
    ebv_sfd_std=float(dust.findtext('stdSFD').split()[0])))
source=save(Path('source.csv'),dict(name=name,team_release=m['team_release'],qflag=s['qflag'],
    redshift=m['redshift'],inclination_r_deg=s['optical_inc_r'],beam_major_arcsec=beam,
    supported_radius_arcsec=rad,full_stellar_annuli=int(rad/beam)))
stars=root/'rar_p2_wallaby_optgeom_additional_20261217/stellar_profiles.csv'
sps.main(source,stars,ebv,root/'wallaby_dr1_paper2_sps_templates',expected=1)
profile=Path('stellar_mass_profiles.csv')
assert len(force.read(profile))==24
out=Path('accelerations.csv')
force.main(source,profile,hi/'hi_profiles.csv',out,int(os.environ['SLURM_CPUS_PER_TASK']),expected=1)
rows=force.read(out)
assert len(rows)==40
for prior in force.PRIORS:
    for radius in np.arange(5)+.5:
        part=[r for r in rows if r['prior']==prior and float(r['radius_beams'])==radius]
        assert len(part)==4
        g=np.array([[float(r[k]) for r in part] for k in ('g_baryon_m_s2','g_qumond_m_s2')])
        assert np.isfinite(g).all()
        print(prior,radius,g.min(axis=1),g.max(axis=1))
