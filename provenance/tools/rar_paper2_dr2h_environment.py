"""Newtonian stellar field scale at J130235 from the other KT group members."""
import csv
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.constants import GM_sun, pc

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

association, = [r for r in read('associations.csv') if r['name']=='WALLABY J130235-113803']
assert association['pgc']=='963477' and association['group_pgc']=='45146'
centre=SkyCoord(float(association['centre_ra']),float(association['centre_dec']),unit='deg')
members={r['pgc']:r for r in read('members.csv') if r['group_pgc']=='45146'}
catalog={line[:7].strip():line for line in Path('kt.txt').read_text('latin1').splitlines()
         if line[134:141].strip()=='45146'}
assert catalog.keys()==members.keys() and len(catalog)==5
a0=1.2e-10
solar=3.27  # Willmer 2018, 2MASS Ks Vega
rows=[]
for pgc,r in members.items():
    if pgc==association['pgc']:
        continue
    line=catalog[pgc]
    ra,dec=float(line[37:45]),float(line[46:54])
    assert (ra,dec)==(float(r['ra']),float(r['dec']))
    sky=SkyCoord(ra,dec,unit='deg')
    angle=centre.separation(sky).rad
    pa=centre.position_angle(sky).rad
    mag=float(line[102:107])
    # Maximize flux-derived luminosity / squared 3D distance over
    # all positive companion distances at fixed target distance.
    # d^2 / (D^2+d^2-2Dd cos(theta)) <= 1/sin(theta)^2.
    assert 0<angle<np.pi/2
    scale=GM_sun.value*10**(.4*(solar-mag))/(10*pc.value)**2/a0
    bound=scale/np.sin(angle)**2
    equal=scale/(2*np.sin(angle/2))**2
    for ratio in (.5,1.,1/np.cos(angle),2.):
        direct=scale*ratio**2/((1-ratio)**2+4*ratio*np.sin(angle/2)**2)
        assert direct<=bound*(1+1e-12)
    np.testing.assert_allclose(equal/bound,np.cos(angle/2)**2)
    rows.append(dict(pgc=pgc,ks=mag,angle_deg=np.degrees(angle),pa_deg=np.degrees(pa),
                     upper_unit_a0=bound,equal_unit_a0=equal,
                     east=equal*np.cos(angle/2)*np.sin(pa),north=equal*np.cos(angle/2)*np.cos(pa),
                     away=-equal*np.sin(angle/2)))
with open('companions.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0])
    w.writeheader()
    w.writerows(rows)
total=sum(r['upper_unit_a0'] for r in rows)
v=np.array([sum(r[k] for r in rows) for k in ('east','north','away')])
assert 0<np.linalg.norm(v)<=total
print('unit M/L equal distance vector magnitude in a0',np.linalg.norm(v))
print('position angle east of north deg',np.degrees(np.arctan2(*v[:2]))%360)
print('unit M/L scalar upper bound in a0',total)
for strength in (.003,.03,.1):
    print('minimum common effective Ks M/L for',strength,'a0',strength/total)
