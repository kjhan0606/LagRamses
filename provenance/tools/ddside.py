"""Cross-check spatial channel correlations on opposite AW605 sidebands."""
import csv
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.signal import fftconvolve
from ddo154_cube_noise import inspect


def acf(planes):
    x = planes.astype(float)
    assert x.ndim == 3 and np.isfinite(x).all()
    x -= x.mean((1,2),keepdims=True)
    n,h,w = x.shape
    corr = sum(fftconvolve(p,p[::-1,::-1],mode='full') for p in x)
    overlap = np.outer(h-abs(np.arange(1-h,h)),w-abs(np.arange(1-w,w)))
    corr /= n*overlap
    assert corr[h-1,w-1]>0
    return corr/corr[h-1,w-1]


def sample(c,dx,dy):
    h,w = np.array(c.shape)//2
    return c[h+dy,w+dx]


def measure(folder):
    meta = inspect(folder)
    v = np.array(meta['velocity_kms'])
    for record in meta['files']:
        major,minor,pa = record['beam_deg']
        assert major>=minor>0
        theta = np.radians(pa)
        axes = np.array([[np.sin(theta),np.cos(theta)],[np.cos(theta),-np.sin(theta)]])
        sides = {}
        with fits.open(folder/record['file'],memmap=True) as f:
            pix = WCS(f[0].header).celestial.pixel_scale_matrix
            for side,sign in [('low',-1),('high',1)]:
                dv = sign*(v-375.)
                idx = np.flatnonzero((dv>=90)&(dv<=115))
                assert len(idx)>=7 and np.all(np.diff(idx)==1)
                sides[side] = acf(f[0].data[0,idx,256:768,256:768])
        for dx,dy in [(1,0),(0,1),(1,1),(1,-1)]:
            d = np.linalg.norm((axes@pix@[dx,dy])/[major,minor])
            for lag in range(1,1+int(2/d)):
                a,b = lag*dx,lag*dy
                u = lag*d
                def pair(c):
                    return np.array([sample(c,a,b),sample(c,2*a,2*b)])
                beam = 2.**(-2*(u*np.array([1,2]))**2)
                yield record['file'],a,b,u,pair(sides['low']),pair(sides['high']),beam


def bend(r):
    # Variance of X0 - (X- + X+)/2 in units of one sample variance.
    return 1.5-2*r[0]+.5*r[1]


def main(folder):
    p = np.arange(40.).reshape(2,4,5)
    x = p-p.mean((1,2),keepdims=True)
    np.testing.assert_allclose(sample(acf(p),1,-1),
                               (x[:,1:,:-1]*x[:,:-1,1:]).mean()/(x*x).mean())
    assert bend([1,1])==0 and bend([0,0])==1.5
    stats = {}
    with open('lags.csv','w') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow('file dx dy fwhm rho_low rho_high rho_beam var_low var_high var_beam'.split())
        for file,a,b,u,lo,hi,beam in measure(folder):
            values = np.array([[r[0],bend(r)] for r in (lo,hi,beam)])
            assert np.isfinite(values).all() and min(values[:,1])>0
            w.writerow([file,a,b,u,*values.T.ravel()])
            if .5<=u<=2:
                stats.setdefault(file,[]).append(values)
    assert len(stats)==2
    with open('summary.csv','w') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow('file n target statistic other_side beam independent'.split())
        for file,rows in stats.items():
            lo,hi,beam = np.array(rows).transpose(1,0,2)
            for name,target,other in [('low',lo,hi),('high',hi,lo)]:
                errors = [np.sqrt(np.mean((target-model)**2,axis=0))
                          for model in (other,beam,[0,1.5])]
                for key,vals in zip(('rho','bend_variance'),zip(*errors)):
                    w.writerow([file,len(rows),name,key,*vals])


if __name__=='__main__':
    main(Path(sys.argv[1]))
