"""Check the positional NGC 5088 match and H I fits using the fixed S4G ellipse."""
from pathlib import Path
import json

from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np
from rar_paper2_wallaby_optical_geometry import inclination, read, write, offsets
from rar_paper2_wallaby_hi_radial import design, fit_profile, read_maps


def table(name):
    return {r["name"]:r for r in read(Path(name+".csv"))}


im, header = fits.getdata("NGC5088.phot.1.fits", header=True)
mask, other = fits.getdata("NGC5088.1.final_mask.fits", header=True)
assert im.ndim==2 and mask.shape==im.shape and header["BUNIT"].strip()=="MJy/sr"
keys = ("CTYPE1","CTYPE2","CRVAL1","CRVAL2","CRPIX1","CRPIX2","CD1_1","CD1_2","CD2_1","CD2_2")
assert all(header[k]==other[k] for k in keys)
for key in list(header):
    if key.startswith(("A_", "B_", "AP_", "BP_")):
        del header[key]
wcs = WCS(header).celestial
pix = wcs.pixel_scale_matrix*3600.
scale = np.sqrt(abs(np.linalg.det(pix)))
np.testing.assert_allclose(pix.T@pix,np.eye(2)*scale**2,atol=1e-6,rtol=1e-5)
profile = np.genfromtxt("NGC5088.1fx2a_noclean_fin.dat",usecols=(5,7,9,11,50),
                        missing_values="INDEF",filling_values=np.nan)
profile = profile[np.isfinite(profile).all(axis=1)&(profile[:,4]>0)]
assert len(profile)>10 and np.all(np.diff(profile[:,4])>0)
np.testing.assert_allclose(profile[:,:4],np.broadcast_to(profile[0,:4],profile[:,:4].shape))
ellip,theta,x,y=profile[0,:4]
x-=1; y-=1
q=1-ellip
theta=np.deg2rad(theta)
sky_axis=pix @ [-np.sin(theta),np.cos(theta)]
pa=np.rad2deg(np.arctan2(*sky_axis))%180
ra,dec=wcs.wcs_pix2world(x,y,0)
pos=SkyCoord(ra,dec,unit="deg")
cat,=[e for e in read(Path("s4g.csv")) if e["object"]=="NGC5088"]
sep=pos.separation(SkyCoord(float(cat["ra"]),float(cat["dec"]),unit="deg")).arcsec
assert sep<.1
key="WALLABY J132019-123420"
src=table("merged_audit")[key]
meta,=[row for row in read(Path("source_metadata.csv")) if row["name"]==key and row["team_release"]==src["team_release"]]
maps=table("merged_manifest")
counts=table("manifest")
assert maps[key]["file"].endswith("_mom0.fits") and counts[key]["file"].endswith("_chan.fits")
data=read_maps(src,maps,counts,Path(maps[key]["map_dir"]),Path("channel_count"))
east,north=offsets(wcs,np.asarray(x),np.asarray(y),float(src["ra"]),float(src["dec"]))
beam=data["beam_major"]
assert np.hypot(east,north)<beam
geom=dict(variant="s4g_P3",east_arcsec=float(east),north_arcsec=float(north),pa_deg=pa,inclination_deg=inclination(q))
prep=design(src,data,geom)
results=[]
profiles=[]
for correct,penalty,label in ((True,1.,"nominal"),(True,.3,"weak"),(True,3.,"strong"),(False,1.,"uncorrected")):
    fit,rows=fit_profile(src,data,meta,meta,geom,prep,correct,penalty,label)
    results.append(fit)
    profiles.extend(rows)
write(Path("gas_fits.csv"),results)
write(Path("gas_profiles.csv"),profiles)
yy,xx=np.ogrid[:im.shape[0],:im.shape[1]]
dx,dy=xx-x,yy-y
r=scale*np.hypot(-dx*np.sin(theta)+dy*np.cos(theta),(dx*np.cos(theta)+dy*np.sin(theta))/q)
good=(mask==0)&np.isfinite(im)&(im!=0)
annuli=[]
for i in range(14):
    ring=(r>=beam*i)&(r<beam*(i+1))
    area=np.pi*q*beam**2*(2*i+1)
    valid=ring&good
    annuli.append(dict(ring=i+1,outer_arcsec=(i+1)*beam,footprint_fraction=ring.sum()*scale**2/area,
                       usable_fraction=valid.sum()*scale**2/area,
                       median_raw_MJy_sr=np.median(im[valid]) if valid.any() else ""))
write(Path("coverage.csv"),annuli)
report=dict(geometry=geom,axis_ratio=q,pixel_arcsec=scale,p3_cat_offset_arcsec=sep,
            p3_hi_offset_arcsec=float(np.hypot(east,north)),p3_profile_last_arcsec=profile[-1,4],
            minimum_available_fraction=min(a["usable_fraction"] for a in annuli),
            supported=sum(f["supported_crossing"] for f in results),
            minimum_diameter_beams=min((f["diameter_beams"] for f in results if f["supported_crossing"]),default=None),
            scope="Fixed IRAC1 geometry. Coverage is not a detection. Raw pixel values have no sky correction here.")
Path("summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
