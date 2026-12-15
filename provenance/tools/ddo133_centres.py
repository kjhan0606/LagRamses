"""Opposite-pair symmetry at two fixed sky centres without velocity data."""
from pathlib import Path
import sys
import numpy as np
from astropy import units as u
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates
from ddo133_light import photometry, CENTER, read_image, write_csv
from ddo133_baryon_inputs import MAP_NAMES


def sample(image,valid,wcs,world,sigma):
    pitch=3600*np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix)))
    x,y=wcs.world_to_pixel(world)
    def smooth(a):
        return map_coordinates(gaussian_filter(a.astype(float),sigma/pitch,
                               mode='constant'),[y,x],order=1)
    weight=smooth(valid)
    values=smooth(np.where(valid,image,0.))/np.maximum(weight,1e-12)
    return values,weight


def main(data,out):
    p=photometry(data/'s4g')
    # Half-plane of sky offsets on a two-arcsecond lattice.
    east,north=np.meshgrid(np.arange(-165,166,2),np.arange(1,166,2))
    r=np.hypot(east,north)
    keep=r<=165
    r=r[keep]
    sector=np.floor(8*np.arctan2(north[keep],east[keep])/np.pi).astype(int)
    e,n=[np.array([x[keep],-x[keep]])*u.arcsec for x in (east,north)]
    sky=[centre.spherical_offsets_by(e,n) for centre in (p['p3'],CENTER)]
    rows=[]
    for name in ('irac','natural','robust'):
        if name=='irac':
            image,wcs=p['image'],p['wcs']
            valid=(p['mask']==0)&np.isfinite(image)&(image!=0)
        else:
            image,h=read_image(data/MAP_NAMES[int(name=='robust')])
            assert h['BUNIT'].strip()=='JY/B*M/S'
            wcs=WCS(h).celestial
            valid=np.isfinite(image)&(image!=0)
        for sigma in (3.,6.,12.):
            pairs=[sample(image,valid,wcs,c,sigma) for c in sky]
            weights=np.minimum.reduce([w.min(axis=0) for _,w in pairs])
            diff=np.array([abs(a[0]-a[1]) for a,_ in pairs])
            assert np.isfinite(diff).all()
            for threshold in (.5,.8):
                for inner,outer in ((0,66),(66,110),(110,165),(66,165),(0,165)):
                    region=(r>inner)&(r<=outer)
                    ok=region&(weights>=threshold)
                    assert ok.sum()>8
                    def ratio(mask):
                        d=diff[:,mask].mean(axis=1)
                        assert min(d)>0
                        return d[0]/d[1]
                    jack=[ratio(ok&(sector!=k)) for k in range(8)]
                    a,b=diff[:,ok].mean(axis=1)
                    rows.append(dict(tracer=name,sigma=sigma,support=threshold,
                                     inner=inner,outer=outer,pairs=ok.sum(),coverage=ok.sum()/region.sum(),
                                     p3=a,iorio=b,ratio=a/b,omit_min=min(jack),omit_max=max(jack)))
    out.mkdir()
    write_csv(out/'symmetry.csv',rows)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
