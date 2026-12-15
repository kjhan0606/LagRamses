"""Minimum nonnegative axisymmetric ring mass required by opposing H I projections."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from astropy.io import fits
from astropy.wcs import WCS
import n3621 as ref
from lvhis_na import read,save,position

src = Path('provenance/results')
eta = np.tanh(.05*np.log(10)/2)


def minimum(g,kernel):
    a,b = g[:,0],g[:,1]
    need = ((abs(a-b)/eta-a-b)/2).max(axis=1)
    # In units of 1e-11 m/s^2 and 1e8 solar masses per Mpc squared.
    lp = linprog(np.ones(kernel.shape[1]),-kernel,-need,method='highs')
    assert lp.success,lp.message
    dual = -lp.ineqlin.marginals
    assert dual.min()>=-1e-8 and (kernel.T@dual).max()<=1+1e-7
    np.testing.assert_allclose(lp.fun,need@dual,rtol=1e-7,atol=1e-8)
    z = g+(kernel@lp.x)[:,None,None]
    assert (kernel@lp.x-need).min()>=-1e-7
    assert z.min()>0 and abs(np.log10(z[:,0]/z[:,1])).max()<=.050001
    return lp.fun,lp.x


def rings(r,eps):
    radii = np.arange(4,r.max(),8)
    t = (np.arange(2048)+.5)*np.pi/1024
    x,y = radii[:,None]*np.cos(t),radii[:,None]*np.sin(t)
    out = []
    for v in np.unique(r):
        dx = v-x
        out.append((dx/(dx*dx+y*y+eps**2)**1.5).mean(1))
    return np.array(out)[np.searchsorted(np.unique(r),r)]*ref.G*1e19/(1e6*ref.arc)**2


def main(folder):
    result,summary,fields = [],[],{}
    for row in read(src/'lvhis_origins_1761157/common.csv'):
        num = int(row['id'])
        def rows(path):
            return [v for v in read(src/path) if int(v['id'])==num]
        lv, = rows('lvhis_1759922/screen.csv')
        geom, = rows('lvhis_outer_1760979/screen.csv')
        ref.pa = np.deg2rad(float(geom['pa']))
        ref.c = np.cos(np.deg2rad(float(lv['inc_deg'])))
        mids = np.array(row['mids'].split(),int)
        r = mids[:,None]+int(geom['spacing'])*np.array([-1,0,1])
        ref.r,ref.sites = r,r[:,:,None,None,None]*ref.rays
        with np.load(src/f'lvhis_flux_1761199/gas{num}.npz') as f:
            i,j,flux = f['x'],f['y'],f['flux_jykms']
        w = WCS(fits.getheader(folder/f'LVHIS{num:03d}.na.mom0.fits')).celestial
        off = (np.arange(6)+.5)/6-.5
        du,dv = np.meshgrid(off,off)
        sky = w.pixel_to_world(i[:,None]+du.ravel(),j[:,None]+dv.ravel()).transform_to(position(lv).skyoffset_frame())
        coords = ref.xy(sky.lon.arcsec.ravel(),sky.lat.arcsec.ravel())
        mass = np.repeat(flux*235600*1.33/(1e6*ref.arc)**2/36,36)
        fields[f'r{num}'] = r
        for eps in (16,32):
            kernel = rings(r,eps)
            fields[f'k{num}_{eps}'] = kernel
            for s in [dict(lo=0,east=0,north=0)]+rows('lvhis_w1_1761130/symmetry.csv'):
                origin = int(s['lo'])
                centre = ref.xy(int(s['east']),int(s['north']))
                gas,zero = ref.field(coords-centre[:,None],mass,4,eps)
                if num==31:
                    with np.load(src/'n3621_relative_1761289/fields.npz') as f:
                        np.testing.assert_allclose(gas,f[f'g4_{origin}_{eps}'],rtol=1e-11,atol=1e-22)
                        np.testing.assert_allclose(zero,f[f'centre_g4_{origin}_{eps}'],rtol=1e-11,atol=1e-22)
                rel = (gas-ref.rays@zero)*1e11
                fields[f'g{num}_{eps}_{origin}'] = rel
                light, = [v for v in rows('lvhis_light_1761248/summary.csv') if int(v['origin'])==origin]
                budget = .7*max(float(light[m])+float(light['sky_'+m]) for m in ('median','clipped'))/1e8
                assert budget>0 and int(light['outer'])==r.max()
                for a,mid in enumerate(mids):
                    val,weights = minimum(rel[a],kernel[a])
                    fields[f'm{num}_{eps}_{origin}_{mid}'] = weights
                    result.append(dict(id=num,eps=eps,origin=origin,mid=mid,minimum=val,
                                       budget=budget,ratio=val/budget))
        for mid in mids:
            vals = [v['ratio'] for v in result if v['id']==num and v['mid']==mid]
            assert len(vals)==8
            summary.append(dict(id=num,mid=mid,low=min(vals),high=max(vals),within=sum(v<=1 for v in vals)))
    assert len(result)==544
    save('trials.csv',result)
    save('summary.csv',summary)
    np.savez_compressed('rings.npz',**fields)


if __name__=='__main__':
    g = np.ones((3,2,11))
    assert minimum(g,np.eye(3))[0]==0
    g[:,0] += 2*eta
    np.testing.assert_allclose(minimum(g,np.eye(3))[0],0)
    g[:,0] += 2*eta
    np.testing.assert_allclose(minimum(g,np.eye(3))[0],3*(1-2*eta))
    main(Path(sys.argv[1]))
