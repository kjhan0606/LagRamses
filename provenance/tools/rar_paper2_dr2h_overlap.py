"""Identify repeated positions and conservative mask overlaps without kinematics."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from rar_paper2_wallaby_frame import RESULTS, FRAME, PRIOR, read_csv, coords
from rar_paper2_wallaby_optical_geometry import verified, write

def index(path):
    rows = read_csv(RESULTS/path)
    keyed = {r["name"]:r for r in rows}
    assert len(keyed)==len(rows)
    return keyed

def main(s4g, count_dir):
    full = index("wallaby_dr2_morphology_inputs/morphology.csv")
    old = index("wallaby_dr2_mom0_inputs/files.csv")
    earlier = index("rar_wallaby_dr2_screen_1765059/screen.csv")
    assert len(full)==80 and full.keys()==earlier.keys()
    assert len(old)==22 and old.keys()=={k for k,r in earlier.items() if r["review_moment0"]=="1"}
    registry = index("wallaby_dr2h_paper2_frame/frame.csv")
    assert registry.keys()==full.keys()
    assert {k for k,r in registry.items() if r["disposition"]=="prior_imaging_subset"}==old.keys()
    frame = {k:r for k,r in registry.items() if r["disposition"]=="review_imaging"}
    maps = index("rar_p2_dr2h_chancount_1773200/manifest.csv")
    coverage = index("rar_p2_dr2h_optical_1769304/footprint.csv")
    assert len(frame)==55 and frame.keys()==maps.keys()==coverage.keys()
    assert frame.keys()<=full.keys() and not frame.keys() & old.keys()
    targets = coords(frame.values(),"ra","dec")
    # The other 25 DR2 positions include the 22 previously imaged targets.
    prior,labels=[],[]
    for path,key,ra,dec,unit in PRIOR:
        if path.startswith("wallaby_dr2_morphology_inputs/"):
            continue
        rows=read_csv(RESULTS/path)
        prior.extend(coords(rows,ra,dec,unit))
        labels.extend(path.split("/")[0]+":"+r[key] for r in rows)
    dr1=read_csv(FRAME)
    assert len(prior)==1007 and len(dr1)==711
    prior.extend(coords(dr1,"ra","dec"))
    labels.extend("DR1:"+r["name"] for r in dr1)
    others=[r for name,r in full.items() if name not in frame]
    prior.extend(coords(others,"ra","dec"))
    labels.extend(("DR2_imaged:" if r["name"] in old else "DR2_other:")+r["name"] for r in others)
    stars=read_csv(s4g)
    idx,dist,_=targets.match_to_catalog_sky(coords(stars,"ra","dec"))
    catalog=SkyCoord(prior)
    separation=targets[:,None].separation(catalog[None,:]).arcsec
    internal=targets[:,None].separation(targets[None,:]).arcsec
    np.fill_diagonal(internal,np.inf)
    radius=[]
    for target,(name,r) in zip(targets,frame.items()):
        meta=maps[name]
        assert r["id"]==full[name]["id"]==meta["id"] and meta["team_release"]==r["team_release"]
        assert target.separation(coords([full[name]],"ra","dec")[0]).arcsec<.01
        assert meta["file"].endswith("_chan.fits") and meta["status"]=="downloaded"
        counts,head=fits.getdata(verified(count_dir/meta["file"],meta),header=True)
        y,x=np.where(counts.squeeze()>0)
        sky=WCS(head).celestial.pixel_to_world(x,y)
        # Add a full 2-arcsec pixel to enclose the pixel corners.
        assert np.max(WCS(head).celestial.proj_plane_pixel_scales()[0].to_value("arcsec"))<=2.01
        radius.append(float(target.separation(sky).arcsec.max())+2.)
    radius=np.asarray(radius)
    assert np.isfinite(radius).all()
    gaps=internal-radius[:,None]-radius[None,:]
    rows=[]
    names=list(frame)
    for i,name in enumerate(names):
        near=int(separation[i].argmin())
        paired=int(gaps[i].argmin())
        related=np.where(separation[i]<=120+radius[i])[0]
        rows.append(dict(name=name,primary=coverage[name]["primary_priority"],
                         dr10=coverage[name]["dr10_centre"],radius_arcsec=radius[i],
                         nearest_external=labels[near],external_arcsec=separation[i,near],
                         external_within_120=int(separation[i,near]<=120),
                         buffered_external="|".join(labels[j] for j in related),
                         closest_mask=names[paired],mask_gap_arcsec=gaps[i,paired],
                         neighbour_arcsec=internal[i].min(),
                         nearest_s4g=stars[idx[i]]["object"],s4g_arcsec=dist[i].arcsec))
    write(Path("overlap.csv"),rows)
    print("55 unique registered names, 22 previous imaging priorities excluded")
    print("External coordinates",len(labels))
    print("Within 120 arcsec of an external centre",sum(r["external_within_120"] for r in rows))
    print("Within 120 arcsec plus mask radius",sum(bool(r["buffered_external"]) for r in rows))
    print("Within-frame pairs <=120 arcsec",np.count_nonzero(np.triu(internal<=120,1)))
    print("Within-frame intersecting bounding discs",np.count_nonzero(np.triu(gaps<=0,1)))
    print("Minimum separation from external centre (arcsec)",separation.min())
    print("Minimum internal separation and bounding gap (arcsec)",internal.min(),gaps.min())

if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
