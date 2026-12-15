"""Channel-by-channel matched DDO 168 H I centroids on identical spectral windows."""
import sys
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter1d
from ddo168_beam import kernel
from ddo168_moments import maps,fit,read,root,SkyCoord,PA,R,W,write_table,fits,WCS,SCALE

def extract(src):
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
    return velocities,common,X,Y,spectra
