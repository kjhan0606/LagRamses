"""Local optically thin H I calibration from integrated intensities only."""
import sys
from hashlib import md5
from pathlib import Path
from astropy.io import fits
from astropy.constants import c,k_B,pc,M_sun
from lvhis_na import WCS,save
import numpy as np

base = Path(sys.argv[1])
checks = {
    'NGC2541': ('ecb6bc9832709f9ae3449eaf6695c936','2b27d2a6a6156814315e50dad8be0e35'),
    'NGC4414': ('8c77ba6b8c58868511415fe3b767dc2a','d7f12561acd3fb8740b5a1d61faebb97')}
rows = []
for name,(mi,mc) in checks.items():
    def load(rel,expected):
        path = base/rel
        assert md5(path.read_bytes()).hexdigest()==expected
        data,h = fits.getdata(path,header=True)
        return data.squeeze().astype(float),h
    I,h = load('moment0/'+name+'-HR_mom0m.fits',mi)
    C,hc = load('dr1v2/'+name+'-HR_coldens.fits',mc)
    assert I.shape==C.shape and I.ndim==2
    assert WCS(h).celestial.to_header()==WCS(hc).celestial.to_header()
    for key in ('BMAJ','BMIN','BPA','BUNIT'):
        assert h[key]==hc[key]
    assert h['BUNIT'].upper()=='JY/BEAM.KM/S'
    a,b = h['BMAJ']*3600,h['BMIN']*3600
    beam = np.pi*a*b/(4*np.log(2))
    sr = np.deg2rad(1/3600)**2
    K = 1e-26*(c.value/1.420405752e9)**2/(2*k_B.value*beam*sr)
    column = 1.823e18*K
    sigma = column*1e4*1.6735575e-27*pc.value**2/M_sun.value
    pix = WCS(h).celestial.proj_plane_pixel_area().value*3600**2
    ok = np.isfinite(I)&(I>0)
    other = np.isfinite(C)&(C>0)
    use = ok&other
    assert use.sum()>100
    ratio = C[use]/I[use]
    scale = np.median(ratio)
    power = int(np.rint(np.log10(column/scale)))
    rel = ratio*10.**power/column-1
    flux = I[ok].sum()*pix/beam
    mass = I[ok].sum()*sigma*pix*sr*1e12
    assert abs(mass/(2.356e5*flux)-1)<.005
    rows.append(dict(name=name,bunit=h['BUNIT'],major=a,minor=b,positive=ok.sum(),
                     different=(ok^other).sum(),negative=(I<0).sum(),K=K,column=column,
                     sigma=sigma,ratio=scale,power=power,median_bias=np.median(rel),
                     max_abs_bias=np.max(abs(rel)),scatter=np.max(abs(ratio/scale-1)),
                     flux_positive=flux,mass_per_mpc2=mass,peak_sigma=I[ok].max()*sigma))
save('summary.csv',rows)
