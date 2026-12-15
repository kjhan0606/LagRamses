"""Static common-beam forces with and without a total gas mass match."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.signal import fftconvolve
from ddo133_axisbeam import source,matching_kernel,beam_covariance
from ddo133_maps import PARENT,LIGHT,CENTER,INCLINATION_DEG,SkyCoord,positions,axes,balanced,register
from ddo133_mass import measure,write_csv


def main(data,out):
    out.mkdir()
    root=Path(__file__).resolve().parents[1]/'results'
    maps=json.loads((PARENT/'ddo133_maps.json').read_text())['maps']
    na,rb=[beam_covariance(next(r for r in maps if marker in r['file'])) for marker in ('_NA_','_R_')]
    hi,w=source(data,'robust')
    kernel=matching_kernel(na-rb,w.pixel_scale_matrix*3600)
    img=fftconvolve(hi,kernel,mode='same')
    # Suppress FFT roundoff outside finite support, audit total signed flux.
    y,x=np.nonzero(abs(img)>np.max(abs(img))*1.e-13)
    mass=img[y,x]
    np.testing.assert_allclose(mass.sum(),hi.sum(),rtol=1.e-10)
    sky=w.pixel_to_world(x,y)
    p3=SkyCoord(*json.loads((LIGHT/'geometry.json').read_text())['p3_icrs_deg'],unit='deg')
    rows=[]
    for name,centre in [('p3',p3),('iorio',CENTER)]:
        xy=positions(sky,centre,axes(INCLINATION_DEG,20))
        r=np.hypot(*xy)
        m,audit=balanced(r,mass,np.r_[0.,np.arange(16.5,r.max()+11.01,11.)])
        gas=register(xy,m)
        with np.load(root/f'ddo133_maps_1753106/products/{name}_20.npz') as z:
            stars=z['extended']*(.3/.5)
            np.testing.assert_allclose(gas.sum(),z['robust'].sum(),rtol=1e-10)
            factor=z['natural'].sum()/gas.sum()
        for label,scale in [('smoothed',1.),('normalized',factor)]:
            fields,errors=measure(stars,gas*scale,'fine',None,'')
            np.savez_compressed(out/f'{name}_{label}.npz',**fields)
            row=dict(origin=name,map=label,gas_msun=gas.sum()*scale,stellar_msun=stars.sum(),
                     factor=scale,negative=audit['removed_negative_fraction'],
                     q_angular=errors['q_angular_ms2'],g_angular=errors['g_angular_ms2'])
            rows.append(row)
            print(row,flush=True)
    write_csv(out/'checks.csv',rows)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
