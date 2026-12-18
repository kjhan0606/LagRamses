"""Check the actual selected pixels in the two flagged DR2 fields."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS


from rar_paper2_wallaby_maps import read_csv, write_csv
from rar_paper2_wallaby_optical_geometry import verified

base=Path("provenance/results")
a,b,c,d,e=["WALLABY J"+name for name in ("131114+032353","131122+032431","130311-172230",
                                          "130323-172339","130314-172514")]
screen=read_csv(base/"rar_p2_dr2h_overlap_1773240/overlap.csv")
assert {r["name"] for r in screen if float(r["mask_gap_arcsec"])<=0}=={a,b}
assert {r["name"] for r in screen if r["buffered_external"]}=={c,d}
catalog={r["name"]:r for r in read_csv(base/"wallaby_dr2h_paper2_frame/frame.csv")}
receipts={r["name"]:r for r in read_csv(base/"rar_p2_dr2h_chancount_1773200/manifest.csv")}
assert catalog[e]["disposition"]=="prior_position" and e not in receipts
receipts[e],=read_csv(Path("neighbour.csv"))
assert receipts[e]["name"]==e and receipts[e]["sha256"]=="59fb02185b45c089f94f52a2c4b2b17e8930df4e4758efe6f340911554e0c464"
grids={}
for name in (a,b,c,d,e):
    r=receipts[name]
    assert r["status"]=="downloaded" and r["file"].endswith("_chan.fits"), r
    root=Path(".") if name==e else Path(sys.argv[1])
    data,h=fits.getdata(verified(root/r["file"],r),header=True)
    wcs=WCS(h).celestial
    y,x=np.where(data.squeeze()>0)
    assert len(x)>0
    centre=wcs.pixel_to_world(x,y)
    radius=max(centre.separation(wcs.pixel_to_world(x+dx,y+dy)).arcsec.max()
               for dx in (-.5,.5) for dy in (-.5,.5))
    assert 1.40<radius<1.45
    grids[name]=wcs,x,y,centre,radius

rows=[]
for first,second in ((a,b),(c,d),(c,e),(d,e)):
    assert receipts[first]["team_release"]==receipts[second]["team_release"]
    w,x,y,sky,r1=grids[first]
    w2,x2,y2,sky2,r2=grids[second]
    xx,yy=w.world_to_pixel(sky2)
    pix=np.stack((xx,yy),axis=1)
    residual=np.max(np.abs(pix-pix.round()))
    separation=sky2.match_to_catalog_sky(sky)[1].arcsec
    # For different tangent planes measure the sky distance, never snap to a common grid.
    lower=separation.min()-r1-r2
    rows.append(dict(first=first,second=second,pixels_1=len(x),pixels_2=len(x2),
                     grid_error_pixel=residual,corner_clearance_arcsec=lower,
                     closest_centres_arcsec=separation.min(),
                     pixels_2_within_12arcsec=int((separation<=12).sum()),
                     pixels_1_within_12arcsec=int((sky.match_to_catalog_sky(sky2)[1].arcsec<=12).sum())))
write_csv(Path("pairs.csv"),rows)
