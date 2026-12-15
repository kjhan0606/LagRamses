"""Exploratory W1 point symmetry in concentric sky annuli, no observed velocities."""
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy import units as u
from lvhis_na import read,save,position

tiles = {30:'1642m485_ac51',31:'1691m334_ac51',66:'2132m652_ac51',75:'2656m652_ac51'}
axis = np.arange(-40,41,2)
centres = np.stack(np.meshgrid(axis,axis),-1).reshape(-1,2)
def solve(sample,lo,hi):
    theta = np.arange(32)*np.pi/32
    rays = np.stack([np.cos(theta),np.sin(theta)],-1)
    delta = (np.arange(lo,hi,4)[:,None,None]*rays).reshape(-1,2)
    score = []
    for batch in np.array_split(centres,18):
        a,b = (sample(batch[:,None,:]+sign*delta) for sign in [-1,1])
        good = np.isfinite(a+b)
        measure = np.nanmedian(abs(a-b),axis=1)
        score.extend(np.where(good.mean(1)>=.95,measure,np.inf))
    k = np.argmin(score)
    assert np.isfinite(score[k])
    return centres[k],score[k],score[len(score)//2]

def synthetic(q):
    return np.exp(-np.sum(((q-[8,-6])/[24,30])**2,axis=-1))
np.testing.assert_array_equal(solve(synthetic,12,44)[0],[8,-6])
rows = []
for obj in read('provenance/results/lvhis_1759922/screen.csv'):
    num = int(obj['id'])
    if num not in tiles:
        continue
    tile = tiles[num]
    data,h = fits.getdata(Path(sys.argv[1])/(tile+'.fits.gz'),header=True)
    assert h['BAND']==1 and h['COADDID']==tile and h['BUNIT']=='DN'
    w = WCS(h).celestial
    origin = position(obj)
    # Interpolate a 1 arcsec sky grid once. Trial offsets are in this tangent frame.
    grid = np.arange(-180,181)
    e,n = np.meshgrid(grid,grid)
    sky = SkyCoord(e*u.arcsec,n*u.arcsec,frame=origin.skyoffset_frame()).icrs
    x,y = w.world_to_pixel(sky)
    field = map_coordinates(data.astype(float),[y,x],order=1,cval=np.nan)
    def sample(q):
        return map_coordinates(field,[180+q[...,1],180+q[...,0]],order=1,cval=np.nan)
    for lo,hi in [(12,44),(44,80),(80,128)]:
        (east,north),best,zero = solve(sample,lo,hi)
        rows.append(dict(id=num,tile=tile,lo=lo,hi_exclusive=hi,east=east,north=north,
                         boundary=int(max(abs(east),abs(north))==40),best_dn=best,origin_dn=zero))
assert len(rows)==12
save('symmetry.csv',rows)
