"""Compare native and common-resolution moment estimators on fixed paired pixels."""
from pathlib import Path
import sys
import numpy as np
from scipy.signal import fftconvolve
from ddo168_moments import (read,root,fit,pressure,R,W,PA,SCALE,fits,WCS,SkyCoord,write_table)
from ddo168_beam import kernel,match


def load(name):
    arrays = []
    for suffix in ('X0_P_R','XMOM1','XMOM2'):
        f = src/f'DDO168_{name}_{suffix}.FITS'
        a,h = fits.getdata(f,header=True)
        assert w.wcs.compare(WCS(h).celestial.wcs,tolerance=1e-8)
        assert h['BUNIT'].strip()==('JY/B*M/S' if not arrays else 'METR/SEC')
        k,cov = kernel(h,cd,13.5)
        if not arrays:
            beam = cov
        np.testing.assert_allclose(cov,beam)
        arrays.append(a.squeeze().astype(float))
    a,v,s = arrays
    ok = np.isfinite(a+v+s)&(a>0)&(v>0)&(s>0)
    return h,ok,np.where(ok,a,0.),np.where(ok,v/1000-190.,0.),np.where(ok,s/1000,0.)


def smooth(I,v,s,k):
    def conv(z):
        return fftconvolve(z,k,mode='same')
    a = conv(I)
    valid = a>a.max()*1e-9
    def mean(z):
        return np.divide(conv(I*z),a,out=np.zeros_like(a),where=valid)
    mu = mean(v)
    intrinsic = mean(s*s)
    extra = mean(v*v)-mu*mu
    assert extra[valid].min()>-0.01 and intrinsic[valid].min()>-0.01
    np.testing.assert_allclose([a[valid].sum(),(a*mu).sum(),(a*(intrinsic+extra+mu**2)).sum()],
                               [I.sum(),(I*v).sum(),(I*(s*s+v*v)).sum()],rtol=1e-6)
    return a,mu,np.sqrt(np.maximum(intrinsic,0)),np.sqrt(np.maximum(intrinsic+extra,0))


base,out,src = map(Path,sys.argv[1:])
out.mkdir()
old = read(base/'ddo168_moments_1756264/products/summary.csv')
row, = [d for d in read(root/'ddo168_light_1755630/products/summary.csv') if d['method']=='all']
centre = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
w = WCS(fits.getheader(src/'DDO168_NA_X0_P_R.FITS')).celestial
cd = w.pixel_scale_matrix*3600
y,x = np.indices((1024,1024))
x0,y0 = w.world_to_pixel(centre)
e,n = cd@np.array([(x-x0).ravel(),(y-y0).ravel()])*SCALE
keep = np.hypot(e,n)<5
X = e[keep]*np.sin(PA)+n[keep]*np.cos(PA)
Y = e[keep]*np.cos(PA)-n[keep]*np.sin(PA)
maps = {name:load(name) for name in ('NA','R')}
both = maps['NA'][1]&maps['R'][1]
rows,profiles,summary = [],[],[]


def evaluate(name,mode,beam,mask,a,v,s):
    I = np.where(mask,a,0.).ravel()[keep]
    vel = v.ravel()[keep]+190.
    disp = s.ravel()[keep]
    assert I.min()>=0
    for inc in sorted({float(d['inc']) for d in old}):
        yy = Y/np.cos(np.deg2rad(inc))
        r,t = np.hypot(X,yy),np.arctan2(yy,X)
        pc = {h:pressure(r,I,disp,h) for h in (.25,.4)}
        for width in (.16,.24):
            for m in (1,3):
                rot,_,cover,cond = fit(r,t,I,vel,inc,width,m)
                assert max(cond)<5
                raw = W@np.log10(rot**2/R)
                for h,(dp,sig) in pc.items():
                    ref, = [d for d in old if d['map']==name and float(d['inc'])==inc and
                            float(d['width'])==width and int(d['order'])==m and float(d['smoothing'])==h]
                    assert min(rot**2+dp)>0
                    bend = W@np.log10((rot**2+dp)/R)
                    if mode=='native':
                        np.testing.assert_allclose([raw,bend],[float(ref['raw']),float(ref['corrected'])],
                                                   atol=1e-12,rtol=0)
                    key = dict(map=name,mode=mode,beam=beam,inc=inc,width=width,order=m,h=h)
                    rows.append(dict(**key,raw=raw,bend=bend,coverage=min(cover),
                                     q_res=bend-float(ref['q']),h_res=bend-float(ref['halo'])))
                    for j,rad in enumerate(R):
                        profiles.append(dict(**key,r=rad,rotation=rot[j],disp=sig[j],pressure=dp[j]))


for name,(hdr,mask,I,v,s) in maps.items():
    evaluate(name,'native',0,mask,I,v,s)
    evaluate(name,'intersection',0,both,I,v,s)
    for beam in (13.5,18.):
        k,_ = kernel(hdr,cd,beam)
        match(src/f'DDO168_{name}_X0_P_R.FITS',beam)
        for pre in (False,True):
            a,mu,within,total = smooth(I*both if pre else I,v,s,k)
            assert np.all(a[both]>a.max()*1e-9)
            if not pre:
                evaluate(name,'within',beam,both,a,mu,within)
            evaluate(name,'pre_mask' if pre else 'matched',beam,both,a,mu,total)

for key in sorted({(d['inc'],d['beam'],d['mode']) for d in rows}):
    group = [d for d in rows if (d['inc'],d['beam'],d['mode'])==key]
    a,b = [[d for d in group if d['map']==n] for n in ('NA','R')]
    assert len(a)==len(b)==8
    assert all(all(u[k]==v[k] for k in ('width','order','h')) for u,v in zip(a,b))
    delta = [u['bend']-v['bend'] for u,v in zip(a,b)]
    summary.append(dict(inc=key[0],beam=key[1],mode=key[2],NA_min=min(d['bend'] for d in a),
                        NA_max=max(d['bend'] for d in a),R_min=min(d['bend'] for d in b),
                        R_max=max(d['bend'] for d in b),gap_min=min(delta),gap_max=max(delta),
                        min_res=min(min(d['q_res'],d['h_res']) for d in group),
                        above_both=sum(min(d['q_res'],d['h_res'])>0 for d in group)))
assert len(rows)==1024
write_table(out/'summary.csv',summary)
write_table(out/'cases.csv',rows)
write_table(out/'profiles.csv',profiles)
