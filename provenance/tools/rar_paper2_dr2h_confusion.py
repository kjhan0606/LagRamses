"""Check the actual selected pixels in the two flagged DR2 fields."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from rar_paper2_wallaby_channel_count import locate_channel
from rar_paper2_wallaby_maps import download, read_csv, write_csv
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
source=dict(catalog[e])
source["plane"]=receipts[c]["plane"].replace(c.replace(" ","_"),e.replace(" ","_"))
source["file"]=receipts[c]["file"].replace(c.replace(" ","_"),e.replace(" ","_")).replace("_chan.","_mom0.")
receipts[e]=download(locate_channel(source),Path("."))
write_csv(Path("neighbour.csv"),[receipts[e]])
grids={}
for name in (a,b,c,d,e):
    r=receipts[name]
    assert r["status"]=="downloaded" and r["file"].endswith("_chan.fits"), r
    root=Path(".") if name==e else Path(sys.argv[1])
    data,h=fits.getdata(verified(root/r["file"],r),header=True)
    wcs=WCS(h).celestial
    y,x=np.where(data.squeeze()>0)
    assert len(x)>0
    grids[name]=wcs,x,y,wcs.pixel_to_world(x,y)

rows=[]
for first,second in ((a,b),(c,d),(c,e),(d,e)):
    assert receipts[first]["team_release"]==receipts[second]["team_release"]
    w,x,y,sky=grids[first]
    w2,x2,y2,sky2=grids[second]
    xx,yy=w.world_to_pixel(sky2)
    pix=np.stack((xx,yy),axis=1)
    residual=np.max(np.abs(pix-pix.round()))
    if not residual < .01:
        raise ValueError("Different pixel lattices")
    p=cKDTree(np.stack((x,y),axis=1))
    dist=p.query(pix.round())[0]
    separation=sky2.match_to_catalog_sky(sky)[1].arcsec
    np.testing.assert_allclose(dist*2,separation,atol=.04,rtol=.002)
    rows.append(dict(first=first,second=second,pixels_1=len(x),pixels_2=len(x2),
                     grid_error_pixel=residual,common_pixels=int((dist==0).sum()),
                     closest_centres_arcsec=separation.min(),
                     pixels_2_within_12arcsec=int((separation<=12).sum()),
                     pixels_1_within_12arcsec=int((sky.match_to_catalog_sky(sky2)[1].arcsec<=12).sum())))
write_csv(Path("pairs.csv"),rows)
