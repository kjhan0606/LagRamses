"""Cross-check published MHONGOOSE positions without velocity fields or spectra."""
import csv
import sys
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from ddo52_fixed_field import write_csv

RESULTS = Path(__file__).resolve().parents[1]/"results"
SAMPLE = RESULTS/"mhongoose_centres"
PIXEL = 7.


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def coordinates(row,key):
    return SkyCoord(row[key+"_ra"],row[key+"_dec"],unit=(u.hourangle,u.deg),frame="icrs")


def offset(centre,target,step):
    shift = target.transform_to(centre.skyoffset_frame())
    d = np.array([shift.lon.arcsec,shift.lat.arcsec])
    integer = np.rint(d/step).astype(int)
    return dict(east_arcsec=d[0],north_arcsec=d[1],e_pix=integer[0],n_pix=integer[1],
                max_abs_remainder_arcsec=max(abs(d-step*integer)))


def audit(radio,out):
    sample = read(SAMPLE/"geometry.csv")
    sparc = [r for r in read(RESULTS/"rar_feature_sample_20261203/centres.csv") if r["catalogue"]=="SPARC"]
    s4g = {r["object"]:r for r in read(SAMPLE/"named.csv")}
    if len(sparc)!=175 or len(sample)!=16 or len({r["id"] for r in sample})!=16:
        raise ValueError("Incomplete sample or coordinate list")
    coords = SkyCoord([float(r["ra_deg"]) for r in sparc],
                      [float(r["dec_deg"]) for r in sparc],unit=u.deg)
    rows,pixels = [],[]
    for r in sample:
        survey = coordinates(r,"survey")
        kin = coordinates(r,"centre")
        dist = coords.separation(survey).arcmin
        k = np.argmin(dist)
        name = r["galaxy"].replace("-G","-")
        rec = dict(galaxy=r["galaxy"],**offset(survey,kin,PIXEL),
                   sparc_nearest=sparc[k]["name"],sparc_arcmin=dist[k],s4g_name=name if name in s4g else None,
                   s4g_to_survey_arcsec=None,s4g_to_kin_arcsec=None,inc_deg=r["inclination_deg"],
                   excluded_deg=r["excluded_deg"])
        if name in s4g:
            entry = s4g[name]
            phot = SkyCoord(float(entry["ra"]),float(entry["dec"]),unit=u.deg)
            rec.update(s4g_to_survey_arcsec=phot.separation(survey).arcsec,
                       s4g_to_kin_arcsec=phot.separation(kin).arcsec)
            if rec["s4g_to_survey_arcsec"]>120:
                raise ValueError("Check catalogue identity")
        folder = radio/"ngc7424" if name=="NGC7424" else radio/"astrometry"/r["id"]
        header = fits.getheader(folder/"r15_t00_mom0_pb.fits")
        w = WCS(header).celestial
        np.testing.assert_allclose(w.pixel_scale_matrix*3600,np.diag([-PIXEL,PIXEL]),atol=1e-6)
        origin = SkyCoord(*w.wcs.crval,unit=u.deg)
        ref = np.array(w.wcs.crpix)-1
        xy = np.array(w.world_to_pixel(survey))
        delta = np.array(w.world_to_pixel(kin))-xy
        frac = delta-np.rint(delta)
        rec.update(dx_pix=delta[0],dy_pix=delta[1],max_pixel_residual=max(abs(frac)),
                   survey_to_reference_arcsec=survey.separation(origin).arcsec,
                   southeast=bool(rec["e_pix"]>0 and rec["n_pix"]<0),
                   nearest_pixel_possible=bool(max(abs(delta))<=.5+.15/PIXEL),
                   single_origin_shift_possible=bool(max(abs(delta))<=1.+.15/PIXEL))
        for label,coord in [("survey",survey),("kin",kin)]+([("p3",phot)] if name in s4g else []):
            x,y = np.array(w.world_to_pixel(coord))-ref
            pixels.append(dict(galaxy=r["galaxy"],origin=label,
                               separation_from_reference_arcsec=origin.separation(coord).arcsec,
                               delta_x_pixels=x,delta_y_pixels=y))
        rows.append(rec)
    write_csv(out/"r15_astrometry.csv",pixels)
    write_csv(out/"positions.csv",rows)
    print("Largest residual in arcsec",max(r["max_abs_remainder_arcsec"] for r in rows))
    print("IRAC named outside SPARC, no published sector exclusions",
          [r["galaxy"] for r in rows if r["sparc_arcmin"]>2 and r["s4g_name"] and not r["excluded_deg"]])


if __name__=="__main__":
    folder,output = map(Path,sys.argv[1:])
    output.mkdir()
    audit(folder,output)
