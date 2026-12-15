"""Quantify separated radio emission before assigning a source to IC 5152."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import label
from astropy.io import fits
from astropy.wcs import WCS
from ic5152 import ROOT,SCALE,ROT,read,save,position,positions,R,ANGLE
from astropy.coordinates import SkyCoord
from astropy import units as u
folder = Path(sys.argv[1])
im,h = fits.getdata(folder/'LVHIS078.na.mom0.fits',header=True)
im = im.squeeze()
w = WCS(h).celestial
origins = [position(next(a for a in read(ROOT/'lvhis_1759922/screen.csv') if a['id']=='78')),
           position(read(folder/'ic5152.csv')[0])]
rows = []
for n in (4,8):
    mask,num = label(np.isfinite(im)&(im>0),np.ones((3,3)) if n==8 else None)
    centre,other = [mask[w.world_to_array_index(o)] for o in origins]
    assert centre>0 and centre==other
    for k,o in enumerate(origins):
        angle = ANGLE[None,:]+np.array([[0.],[np.pi]])
        xy = R.ravel()[:,None,None,None]*np.stack([np.cos(angle),np.sin(angle)],axis=-1)
        e,d = np.moveaxis(xy@np.linalg.inv(ROT).T,-1,0)
        sky = SkyCoord(e*u.arcsec,d*u.arcsec,frame=o.skyoffset_frame()).icrs
        inside = mask[w.world_to_array_index(sky)]==centre
        print(n,k,'supported',inside.sum(),inside.size)
        j,i = np.nonzero(mask)
        coord = positions(w.pixel_to_world(i,j),o,ROT)*SCALE
        rad = np.linalg.norm(coord,axis=0)
        for m in range(1,num+1):
            ids = mask[j,i]==m
            rows.append(dict(connectivity=n,origin=k,component=m,central=int(m==centre),
                             pixels=ids.sum(),fraction=im[j[ids],i[ids]].sum(dtype=float)/im[j,i].sum(dtype=float),
                             nearest=rad[ids].min(),farthest=rad[ids].max(),max_axis=abs(coord[:,ids]).max()))
        print('components',num,'largest',sorted([v for v in rows if v['connectivity']==n and v['origin']==k],
              key=lambda v:-v['pixels'])[:3])
save('components.csv',rows)
