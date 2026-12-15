"""Check raw floating blanks and estimate beam-induced correlation of HI contrasts."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from scipy.spatial.distance import cdist
from lvhis_outer import main, save

report = []

def audit(num,path,im,h,w,orig,r,i,j,step,wider):
    assert (h['BITPIX'],h['BLANK'],h['BSCALE'],h['BZERO'])==(-32,-1,1,0)
    with fits.open(path,do_not_scale_image_data=True) as f:
        offset = f[0].fileinfo()['datLoc']
    raw = np.fromfile(path,dtype='>f4',offset=offset,count=im.size).reshape(im.shape)
    np.testing.assert_array_equal(raw,im)
    finite = np.isfinite(raw)
    np.testing.assert_array_equal(finite & (raw>0),finite & (raw!=h['BLANK']) & (raw>0))
    rad = np.asarray(wider)[:,None]+np.array([-step,0,step])
    idx = np.searchsorted(r,rad)
    np.testing.assert_array_equal(r[idx],rad)
    pix = np.stack((i[idx],j[idx]),axis=-1).reshape(-1,2)
    xy,inv = np.unique(pix,axis=0,return_inverse=True)
    val = raw[xy[:,1],xy[:,0]]
    assert np.all(np.isfinite(val)&(val>0))
    sky = w.pixel_to_world(*xy.T).transform_to(orig.skyoffset_frame())
    east,north = sky.lon.arcsec,sky.lat.arcsec
    assert np.max(np.abs(east))<2000
    p = np.deg2rad(h['BPA'])
    z = np.column_stack(((east*np.sin(p)+north*np.cos(p))/(3600*h['BMAJ']),
                         (east*np.cos(p)-north*np.sin(p))/(3600*h['BMIN'])))
    # Beam autocorrelation for white noise convolved with a Gaussian.
    cov = np.exp(-2*np.log(2)*cdist(z,z,'sqeuclidean'))
    design = np.zeros((len(wider),len(xy)))
    for k,row in enumerate(inv.reshape(len(wider),3,22)):
        for part,weight in zip(row,[-.5,1.,-.5]):
            np.add.at(design[k],part,weight/22)
    assert np.allclose(design.sum(axis=1),0)
    def rank(c):
        assert np.all(np.diag(c)>0)
        a = c/np.sqrt(np.outer(c.diagonal(),c.diagonal()))
        assert np.linalg.eigvalsh(a).min()>-1e-9
        return round(float(len(a)**2/np.sum(a*a)),4)
    report.append(dict(id=num,finite=finite.sum(),nonfinite=(~finite).sum(),
        minus_one=(raw==-1).sum(),negative=(raw<0).sum(),positive=(finite&(raw>0)).sum(),
        samples=len(pix),distinct=len(xy),min_sample=float(val.min()),triples=len(wider),
        pixel_rank=rank(design@design.T),beam_rank=rank(design@cov@design.T)))

main(Path(sys.argv[1]),audit)
assert sum(r['triples'] for r in report)==69
save('audit.csv',report)
