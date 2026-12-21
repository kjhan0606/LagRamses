"""Quantify resolved CO(2-1) intensity coverage on the four fixed PHANGS rings."""
from pathlib import Path
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from vla_angst_metadata import read_csv, write_csv


def probe(root, results, out):
    host, = [t for t in read_csv(results/"phangs_v4_annuli/sources.csv") if t["galaxy"]=="NGC2566"]
    match, = read_csv(results/"phangs_rings_1800866/matches.csv")
    center=SkyCoord(float(host["RA_DEG"]), float(host["DEC_DEG"]), unit="deg")
    pa=float(host["PA_DEG"])*u.deg
    cosi=np.cos(np.deg2rad(float(host["INCL_DEG"])))
    records=[]
    for mask in ("broad","strict"):
        prefix=root/("ngc2566_12m+7m+tp_co21_"+mask)
        maps=[]
        geometry=[]
        for product in ("mom0","emom0"):
            data,h=fits.getdata(str(prefix)+"_"+product+".fits",header=True)
            assert data.ndim==2 and h["OBJECT"].strip()=="NGC2566" and h["BUNIT"].strip()=="K km s-1"
            maps.append(data)
            geometry.append(WCS(h).celestial)
            assert np.isclose(h["BMAJ"],h["BMIN"],rtol=1e-4)
            beam=h["BMAJ"]*3600
            assert 1.2<beam<1.4
        v,e=maps
        assert v.shape == e.shape
        corners=np.array([[0,0],[v.shape[1]-1,v.shape[0]-1],[v.shape[1]//2,v.shape[0]//2]])
        a,b=[w.pixel_to_world(*corners.T) for w in geometry]
        assert a.separation(b).arcsec.max()<.01
        for phase0 in (0.,.25):
            phase=np.deg2rad(np.arange(720)*.5 + phase0)
            for r in [float(match[k]) for k in "abcd"]:
                angle=np.rad2deg(r/(1000*float(host["DIST_MPC"])))*3600
                dx=angle*np.cos(phase)
                dy=angle*cosi*np.sin(phase)
                sky=center.directional_offset_by(pa+np.arctan2(dy,dx)*u.rad,np.hypot(dx,dy)*u.arcsec)
                ix,iy=np.rint(geometry[0].world_to_pixel(sky)).astype(int)
                inside=(ix>=0)&(ix<v.shape[1])&(iy>=0)&(iy<v.shape[0])
                flux,err=(np.full(len(ix),np.nan) for _ in range(2))
                flux[inside]=v[iy[inside],ix[inside]]
                err[inside]=e[iy[inside],ix[inside]]
                valid=np.isfinite(flux)&np.isfinite(err)&(err>0)
                detected=valid&(flux>3*err)
                records.append(dict(mask=mask,phase_deg=phase0,r_kpc=r,beam_arcsec=beam,
                                    image_fraction=inside.mean(),finite_positive_error=valid.mean(),
                                    above_3sigma=detected.mean(),axis_plus=detected[np.cos(phase)>.8].mean(),
                                    axis_minus=detected[np.cos(phase)<-.8].mean()))
    write_csv(out/"co_rings.csv",records)


if __name__ == "__main__":
    probe(*(Path(v) for v in sys.argv[1:]))
