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
    from eso_pair_sources import axes
    from ddo133_baryon_inputs import INCLINATION_DEG,POSITION_ANGLES_DEG
    radii=np.arange(66,166,11)
    angle=(np.arange(128)+.5)*np.pi/128
    disc=radii[:,None]*np.array([np.cos(angle),np.sin(angle)])[:,None,:]
    sector=np.arange(128)//16
    rows=[]
    scores=[]
    for pa in POSITION_ANGLES_DEG:
        transform=axes(INCLINATION_DEG,pa)
        en=np.linalg.solve(transform,disc.reshape(2,-1))
        np.testing.assert_allclose(transform@en,disc.reshape(2,-1),atol=1e-10)
        e,n=[np.array([x,-x])*u.arcsec for x in en]
        sky=[centre.spherical_offsets_by(e,n) for centre in (p['p3'],CENTER)]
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
                    ok=(weights>=threshold).reshape(10,128)
                    d=diff.reshape(2,10,128)
                    counts=ok.sum(axis=1)
                    assert min(counts)>16,counts
                    def mean(mask):
                        return (d*mask).sum(axis=2)/mask.sum(axis=1)
                    a,b=mean(ok)
                    key=dict(pa=pa,tracer=name,sigma=sigma,support=threshold)
                    for radius,count,x,y in zip(radii,counts,a,b):
                        rows.append(dict(**key,radius=radius,pairs=count,p3=x,iorio=y,ratio=x/y))
                    def ratio(mask):
                        x,y=mean(mask).mean(axis=1)
                        return x/y
                    jack=[ratio(ok&(sector!=k)) for k in range(8)]
                    drop=[np.delete(a,k).mean()/np.delete(b,k).mean() for k in range(10)]
                    scores.append(dict(**key,min_pairs=min(counts),iorio_rings=sum(a>b),
                                       ratio=ratio(ok),sector_min=min(jack),sector_max=max(jack),
                                       ring_min=min(drop),ring_max=max(drop)))
    assert len(scores)==36
    out.mkdir()
    write_csv(out/'scores.csv',scores)
    write_csv(out/'rings.csv',rows)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
