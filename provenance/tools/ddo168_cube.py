"""Channel-by-channel matched DDO 168 H I centroids on identical spectral windows."""
import sys
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter1d
from ddo168_beam import kernel
from ddo168_moments import maps,fit,read,root,SkyCoord,PA,R,W,write_table,fits,WCS,SCALE

base,out,src = map(Path,sys.argv[1:])
out.mkdir()
old = read(base/'ddo168_matched_1756313/products/cases.csv')
row, = [d for d in read(root/'ddo168_light_1755630/products/summary.csv') if d['method']=='all']
origin = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
names = ('NA','R')
spectra,noise = [],[]
sl = slice(250,774)
for name in names:
    f = src/f'DDO168_{name}_ICL001.FITS'
    data,h = fits.getdata(f,header=True,memmap=True)
    assert data.shape==(1,103,1024,1024) and h['BUNIT'].strip()=='JY/BEAM'
    w = WCS(h)
    freq = w.spectral.pixel_to_world_values(np.arange(103))/1000
    assert abs(freq[51]-192)<.01 and np.all(np.diff(freq)<0)
    sky = w.celestial
    wm = WCS(fits.getheader(src/f'DDO168_{name}_X0_P_R.FITS')).celestial
    np.testing.assert_allclose(sky.pixel_to_world_values([400,600],[400,600]),
                               wm.pixel_to_world_values([400,600],[400,600]),atol=1e-9,rtol=0)
    cd = sky.pixel_scale_matrix*3600
    k,_ = kernel(h,cd,13.5)
    x0,y0 = sky.world_to_pixel(origin)
    y,x = np.mgrid[250:774,250:774]
    east,north = cd@np.array([(x-x0).ravel(),(y-y0).ravel()])*SCALE
    use = np.hypot(east,north)<4
    e,n,I,_,_ = maps(src,name,origin)
    inside = np.hypot(e,n)<4
    np.testing.assert_allclose([east[use],north[use]],[e[inside],n[inside]],atol=1e-8)
    if not spectra:
        velocities = freq
        common = I[inside]>0
        X = east[use]*np.sin(PA)+north[use]*np.cos(PA)
        Y = east[use]*np.cos(PA)-north[use]*np.sin(PA)
    else:
        np.testing.assert_allclose(freq,velocities,rtol=0,atol=1e-6)
        common &= I[inside]>0
    z = []
    for img in data[0,:,sl,sl]:
        assert np.isfinite(img).all()
        z.append(fftconvolve(img.astype(float),k,mode='same').ravel()[use])
    z = np.asarray(z)
    off = abs(velocities-192)>100
    rms = np.median(abs(z[off]-np.median(z[off])))/.67449
    assert rms>0 and np.isfinite(rms)
    noise.append(rms)
    spectra.append(z/rms)
    print(name,rms,flush=True)
joint = gaussian_filter1d((spectra[0]+spectra[1])/2,1,axis=0)
joint[abs(velocities-192)>85] = -np.inf
peaks = joint.argmax(0)
pix = np.arange(len(peaks))
mask = common.copy()
vfields = {}
for name,z in zip(names,spectra):
    mask &= z[peaks,pix]>3
    for half in (3,7,12):
        idx = peaks[None,:]+np.arange(-half,half+1)[:,None]
        assert idx.min()>=0 and idx.max()<len(z)
        a = z[idx,pix]
        den = a.sum(0)
        mu = (a*velocities[idx]).sum(0)/np.where(den>0,den,1)
        mask &= (den>0)&(abs(mu-velocities[peaks])<10)
        vfields[name,half] = mu
rows,profiles = [],[]
for inc in sorted({float(d['inc']) for d in old}):
    yy = Y/np.cos(np.deg2rad(inc))
    r,t = np.hypot(X,yy),np.arctan2(yy,X)
    for width in (.16,.24):
        for m in (1,3):
            for half in (3,7,12):
                bends = []
                for name in names:
                    v = vfields[name,half]
                    rot,_,cover,cond = fit(r,t,mask,v,inc,width,m)
                    assert max(cond)<5
                    b = W@np.log10(rot**2/R)
                    bends.append(b)
                    ref, = [d for d in old if d['map']==name and float(d['inc'])==inc and
                            d['mode']=='matched' and float(d['beam'])==13.5 and int(d['order'])==m
                            and float(d['width'])==width and float(d['h'])==.25]
                    key = dict(inc=inc,width=width,order=m,channels=2*half+1)
                    for j,rad in enumerate(R):
                        ring = abs(r-rad)<width
                        profiles.append(dict(**key,map=name,r=rad,rotation=rot[j],coverage=cover[j],
                                             retained=sum(mask&ring)/sum(common&ring),bend=b,
                                             published_moment_raw=float(ref['raw'])))
                rows.append(dict(**key,NA=bends[0],R=bends[1],difference=bends[0]-bends[1]))
assert len(rows)==96
write_table(out/'cases.csv',rows)
write_table(out/'profiles.csv',profiles)
write_table(out/'summary.csv',[dict(inc=i,channels=c,natural_min=min(d['NA'] for d in group),
                                    natural_max=max(d['NA'] for d in group),robust_min=min(d['R'] for d in group),
                                    robust_max=max(d['R'] for d in group),min_gap=min(d['difference'] for d in group),
                                    max_gap=max(d['difference'] for d in group),
                                    min_coverage=min(d['coverage'] for d in profiles if d['inc']==i),
                                    min_retained=min(d['retained'] for d in profiles if d['inc']==i))
                               for i in sorted({d['inc'] for d in rows}) for c in (7,15,25)
                               for group in [[d for d in rows if d['inc']==i and d['channels']==c]]])
