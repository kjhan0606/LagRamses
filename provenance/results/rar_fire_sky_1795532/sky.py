"""Locate off-source placements from channel counts only, before cube access."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from scipy.ndimage import distance_transform_edt

sys.path.insert(0,'.')
from forecast import setup, read, write, NAME

RELEASE = 'NGC 4636 TR1'


def support(w):
    mask = (w != 0).any(0)
    y, x = np.nonzero(mask)
    return w[:,y.min():y.max()+1,x.min():x.max()+1]


def best(dist, w):
    mask = (w != 0).any(0)
    ny, nx = mask.shape
    if ny > len(dist) or nx > dist.shape[1]:
        return (-1,0,0)
    out = np.full((len(dist)-ny+1,dist.shape[1]-nx+1),np.inf)
    for y,x in zip(*np.nonzero(mask)):
        np.minimum(out,dist[y:y+out.shape[0],x:x+out.shape[1]],out=out)
    y,x = np.unravel_index(out.argmax(),out.shape)
    assert out[y,x] == dist[y:y+ny,x:x+nx][mask].min()
    return out[y,x],y,x


def main():
    src, _, _, field, response, _, summary = setup()
    assert summary == json.loads(Path('reference.json').read_text())
    assert src['name'] == NAME and src['team_release'] == RELEASE
    w = support(field['weights'])
    assert (w != 0).sum() == 331
    np.savez('weights.npz',weights=w,velocity=response[0])
    maps = {r['name']:r for r in read('DR1_maps') if r['team_release']==RELEASE}
    exclude = {r['name'] for f in ['DR1_targets','DR1extra_targets','rings'] for r in read(f)}
    assert NAME in exclude
    centres = [maps[n] for n in exclude if n in maps]
    sky = SkyCoord([float(r['ra']) for r in centres],[float(r['dec']) for r in centres],unit='deg')
    rms = {r['name']:float(r['rms']) for r in read('DR1_quality') if r['team_release']==RELEASE}
    flags = {r['name']:float(r['qflag']) for r in read('DR1_quality') if r['team_release']==RELEASE}
    rows = []
    for row in read('DR1_chan'):
        name = row['name']
        if row['team_release'] != RELEASE or name in exclude or row['status'] != 'downloaded':
            continue
        rec = maps[name]
        pos = SkyCoord(float(rec['ra']),float(rec['dec']),unit='deg')
        sep = pos.separation(sky).deg.min()
        if sep < .25:
            continue
        path = Path('DR1_counts')/row['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']
        count = fits.getdata(path).squeeze()
        assert count.ndim==2 and np.any(count>0)
        pixel = float(rec['pixel_area_arcsec2'])**.5
        major = float(rec['beam_major_arcsec'])
        assert abs(pixel-6.) < .001 and 29 < major < 32
        dist = distance_transform_edt(np.isfinite(count)&(count==0))*pixel/major
        gap,y,x = best(dist,w)
        alt,yr,xr = best(dist,w.transpose(0,2,1))
        rows.append(dict(name=name,field_id=row['id'],sep_deg=sep,qflag=flags[name],rms=rms[name],
                         ny=len(count),nx=count.shape[1],beam=major,empty2=int((dist>=2).sum()),
                         margin=gap,y=y,x=x,transposed=alt,yt=yr,xt=xr,count_hash=row['sha256']))
    rows.sort(key=lambda r:-r['margin'])
    write('placements',rows)
    print('target shape, channels',w.shape,len(response[0]))
    print('fields',len(rows),'usable empty pixel counts',sum(r['empty2'] for r in rows))
    for k in (0.5,1.,1.5,2.):
        print('minimum margin',k,'fixed',sum(r['margin']>=k for r in rows),
              'either',sum(max(r['margin'],r['transposed'])>=k for r in rows))


if __name__=='__main__':
    main()
