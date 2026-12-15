"""Repeat the spectral extraction with independent peaks on common accepted sightlines."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import gaussian_filter1d
from ddo168_spectra import extract
from ddo168_moments import fit,read,R,W,write_table

base,out,src = map(Path,sys.argv[1:])
out.mkdir()
vel,common,X,Y,spectra = extract(src)
old = read(base/'ddo168_cube_1756349/products/cases.csv')
pix = np.arange(len(X))
names = ('NA','R')


def peak(z):
    a = gaussian_filter1d(z,1,axis=0)
    a[abs(vel-192)>85] = -np.inf
    return a.argmax(0)


joint = peak((spectra[0]+spectra[1])/2)
both = common.copy()
fields = {}
for mode in ('shared','separate'):
    for name,z in zip(names,spectra):
        p = joint if mode=='shared' else peak(z)
        both &= z[p,pix]>3
        for count in (7,15,25):
            half = count//2
            ix = p[None,:]+np.arange(-half,half+1)[:,None]
            assert ix.min()>=0 and ix.max()<len(z)
            a = z[ix,pix]
            den = a.sum(0)
            u = (a*vel[ix]).sum(0)/np.where(den>0,den,1)
            both &= (den>0)&(abs(u-vel[p])<10)
            fields[mode,name,count] = u
    if mode=='shared':
        original = both.copy()
rows,summary = [],[]
for inc in sorted({float(d['inc']) for d in old}):
    yy = Y/np.cos(np.deg2rad(inc))
    r,t = np.hypot(X,yy),np.arctan2(yy,X)
    for count in (7,15,25):
        for mode in ('replay','shared','separate'):
            mask = original if mode=='replay' else both
            sample = []
            for m in (1,3):
                for width in (.16,.24):
                    a = {}
                    for name in names:
                        u = fields['shared' if mode=='replay' else mode,name,count]
                        rot,_,cover,cond = fit(r,t,mask,u,inc,width,m)
                        assert max(cond)<5
                        a[name] = W@np.log10(rot**2/R)
                        if mode=='replay':
                            d, = [d for d in old if float(d['inc'])==inc and int(d['channels'])==count
                                  and float(d['width'])==width and int(d['order'])==m]
                            np.testing.assert_allclose(a[name],float(d[name]),atol=1e-12,rtol=0)
                    ring = np.any(abs(r[:,None]-R)<width,axis=1)
                    sample.append(dict(inc=inc,channels=count,mode=mode,width=width,order=m,
                                       **a,gap=a['NA']-a['R'],coverage=min(cover),
                                       retained=sum(mask&ring)/sum(common&ring)))
            rows.extend(sample)
            key = dict(inc=inc,channels=count,mode=mode)
            for k in ('NA','R','gap','coverage','retained'):
                values = [d[k] for d in sample]
                key[k+'_min'],key[k+'_max'] = min(values),max(values)
            summary.append(key)
assert len(rows)==288
write_table(out/'cases.csv',rows)
write_table(out/'summary.csv',summary)
