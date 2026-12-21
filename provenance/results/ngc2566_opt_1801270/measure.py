"""Compare integrated B light with the published stellar surface density in one optical aperture."""
import csv
from itertools import product
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def pair(s):
    return [float(v) for v in s.split("±")]


def axis(pa):
    a = np.deg2rad(pa)
    return np.array([np.sin(a),np.cos(a)])


def aperture(rings,sigma,semimajor,axis_ratio,pa,offset,inc,disc_pa,n):
    angle = (np.arange(n)+.5)*2*np.pi/n
    ray = np.cos(angle)[:,None]*axis(disc_pa)+np.sin(angle)[:,None]*np.cos(np.deg2rad(inc))*axis(disc_pa+90)
    axes = np.stack([axis(pa)/semimajor,axis(pa+90)/(semimajor*axis_ratio)])
    d = ray@axes.T
    v = axes@offset
    aa,bb,cc = np.sum(d*d,axis=1),d@v,v@v-1
    assert cc < 0 and aa.min()>0
    stop = (-bb + np.sqrt(bb**2-aa*cc))/aa
    assert stop.min()>0 and stop.max()<=rings[-1]
    area = np.pi*np.mean(np.diff(np.minimum(stop[:,None],rings)**2,axis=1),axis=0)
    np.testing.assert_allclose(area.sum(),np.pi*semimajor**2*axis_ratio/np.cos(np.deg2rad(inc)),rtol=1e-9)
    return area*sigma*1e6


def main():
    src = Path("inputs")
    phot = json.loads((src/"inputs.json").read_text())
    t = {k:v for group in phot.values() for k,v in group["values"].items()}
    gal, = [r for r in rows(src/"sources.csv") if r["galaxy"]=="NGC2566"]
    ann = [r for r in rows(src/"annuli.csv") if r["galaxy"]=="NGC2566"]
    mid,sigma = np.array([[float(r[k]) for k in ("r_gal","Sigma_star")] for r in ann]).T
    np.testing.assert_allclose(mid,np.arange(.25,22.,.5))
    assert np.isfinite(sigma).all() and np.all(sigma>0)
    bins = np.arange(0,22.5,.5)
    low,high = [float(r["value"]) for r in rows(src/"limits.csv") if r["quantity"]=="star"]
    assert 0 < low < high < 1
    d,inc,pa = (float(gal[k]) for k in ("DIST_MPC","INCL_DEG","PA_DEG"))
    centre = SkyCoord(t["ra_hms"],t["dec_dms"].replace("−","-"),unit=(u.hourangle,u.deg))
    ph = SkyCoord(float(gal["RA_DEG"])*u.deg,float(gal["DEC_DEG"])*u.deg)
    offset = np.array([v.rad for v in centre.spherical_offsets_to(ph)])*d*1000
    a = np.deg2rad(float(t["B_D25_arcmin"])/120)*d*1000
    e,de = pair(t["outer_I_ellipticity"])
    p,dp = pair(t["outer_I_pa"])
    # For published geometrical errors, vary ellipticity and position angle independently.
    masses = {}
    for ie,ip in product((-1,0,1),repeat=2):
        args = (bins,sigma,a,1-(e+ie*de),p+ip*dp,offset,inc,pa)
        m = aperture(*args,2048)
        np.testing.assert_allclose(m.sum(),aperture(*args,4096).sum(),rtol=2e-7)
        masses[(ie,ip)] = {k:float(m[bins[1:]<=k].sum()) for k in (17,18,22)}
    b,sb = pair(t["Btot"])
    v,sv = pair(t["Vtot"])
    b25,s25 = pair(t["B25"])
    ab = float(t["B_extinction"])
    color = b-v-ab/4.1
    color_check = pair(t["B_minus_I"])[0]-pair(t["V_minus_I"])[0]
    assert abs(color-color_check)<.02 and sb==s25
    mod = 5*np.log10(d)+25
    lum = 10**(.4*(5.44-b25+ab+mod))
    normal = masses[(0,0)][22]
    ranges = [v for m in masses.values() for v in m.values()]
    result=dict(semimajor_kpc=a,centre_separation_arcsec=centre.separation(ph).arcsec,
                color_bv=color,color_bv_crosscheck=color_check,B_luminosity_solar=lum,
                phangs_mass_solar=normal,geometry_and_edge_range=[min(ranges),max(ranges)],
                required_ML_B=[low*normal/lum,high*normal/lum],calibrations={})
    # V-band relations from McGaugh & Schombert (2014), Table 2. Convert to B using
    # the same integrated colour and Willmer (2018) Vega solar magnitudes.
    for name,c0,c1 in (("Bell03",-.628,1.305),("Portinari04",-.654,1.290),
                       ("Zibetti09",-1.075,1.837),("IntoPortinari13",-.900,1.627)):
        def estimate(db,dv):
            bv = color+db-dv
            ml = 10**(c0+c1*bv+.4*(bv-(5.44-4.81)))
            return ml,lum*10**(-.4*db)*ml
        ml,ms = estimate(0.,0.)
        shifts = [estimate(db,dv)[1]/m for db,dv,m in product((-sb,sb),(-sv,sv),(min(ranges),max(ranges)))]
        result["calibrations"][name] = dict(ML_B=ml,scale=ms/normal,perturbed_scale=[min(shifts),max(shifts)])
    return result


if __name__=="__main__":
    print(json.dumps(main(),indent=2,allow_nan=False))
