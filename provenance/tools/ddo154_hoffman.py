"""Propose full-disc circle locations for manual review, never select by predicted speed."""
import json
from pathlib import Path
import sys

import numpy as np
from PIL import Image

PANELS = {"fig11a.png":("rotation_kms",0,60),
          "fig11ba.png":("inclination_deg",50,80),
          "fig11bb.png":("position_angle_deg",210,250)}


def read(path):
    with Image.open(path) as image:
        if image.size!=(612,792) or image.mode!="1":
            raise ValueError("Expected original monochrome raster")
        ink = ~np.asarray(image,dtype=bool)
    # Verify pixel centres on all four frame spines and major x ticks.
    if not (ink[[192,492],132:552].all() and ink[192:493,[132,551]].all()
            and ink[193:207,182:533:50].all()):
        raise ValueError("Recheck frame calibration")
    return ink


def propose(ink,column,lo,hi):
    # The annulus spacing only locates the search window. Infer radius from x.
    x0 = round(132+14.9*column)
    left,right = x0-6,x0+7
    # Sample circumference in eight sectors. Exclude the central vertical
    # column from the interior penalty because the speed bars cross the circles.
    yy,xx = np.mgrid[-4:5,-4:5]
    patches = np.lib.stride_tricks.sliding_window_view(ink[:,left:right],(9,9))[193:484]
    y,x = np.indices(patches.shape[:2])
    y += 197
    x += left+4
    best = np.full(x.shape,-np.inf)
    centre = np.zeros((*x.shape,2))
    for dx in (0.,.5):
        for dy in (0.,.5):
            r = np.hypot(xx-dx,yy-dy)
            sector = np.rint(4*np.arctan2(yy-dy,xx-dx)/np.pi).astype(int)%8
            ring = abs(r-2.8)<=.70
            coverage = sum(patches[:,:,(sector==j)&ring].any(axis=2).astype(float) for j in range(8))
            holes = patches[:,:,(r<1.95)&(abs(xx-dx)>.6)].mean(axis=2)
            core = patches[:,:,ring].mean(axis=2)
            score = coverage+core-2*holes
            change = score>best
            centre[change,0] = x[change]+dx
            centre[change,1] = y[change]+dy
            best[change] = score[change]
    out = []
    for _ in range(4):
        pos = np.unravel_index(np.argmax(best),best.shape)
        if best[pos]<4.:
            break
        cx,cy = centre[pos]
        out.append(dict(x_pixel=float(cx),y_pixel=float(cy),radius_arcsec=float(cx-132),
                        ordinate=float(lo+(492-cy)*(hi-lo)/300),score=float(best[pos])))
        best[abs(centre[:,:,1]-cy)<=3.] = -np.inf
    return out


def run(folder):
    panels = {key:(read(folder/file),lo,hi) for file,(key,lo,hi) in PANELS.items()}
    rows = []
    for i in range(1,28):
        candidates = {key:propose(ink,i,lo,hi) for key,(ink,lo,hi) in panels.items()}
        rows.append(dict(column=i,candidates=candidates,review_required=True))
    return dict(scope="Unreviewed pixel candidates only. No error bars, pressure correction or fit.",
                pixel_origin="zero-based from upper left",columns=rows)


if __name__=="__main__":
    with Path("candidates.json").open("x") as out:
        json.dump(run(Path(sys.argv[1])),out,indent=2,allow_nan=False)
