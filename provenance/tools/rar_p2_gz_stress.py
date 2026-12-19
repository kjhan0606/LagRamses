"""Sensitivity of imaging support to optical core exclusion, masks and source positions."""
import json
import math
from pathlib import Path

import numpy as np

from rar_p2_gz_geometry import get_hdu, grid, keyed
from rar_paper2_wallaby_hi_radial import read_maps, design, fit_profile
from rar_paper2_wallaby_optical_geometry import ellipse_radius, optical_fit, offsets, read, write


def main():
    selected = [row for row in read(Path("comparison.csv")) if row["inclination_window"]=="1"
                and row["supported"]=="7" and int(row["rings"])>=5]
    assert {r["name"] for r in selected}=={"WALLABY J130213-145817","WALLABY J132019-123420"}
    srcs,maps,counts=map(keyed,("merged_audit","merged_manifest","manifest"))
    meta={(r["name"],r["team_release"]):r for r in read(Path("source_metadata.csv"))}
    receipts=json.loads(Path("opt/images.json").read_text())["results"]
    params=read(Path("optical.csv"))
    records,coverage,positions=[],[],[]
    for entry in selected:
        name=entry["name"]
        src=srcs[name]
        data=read_maps(src,maps,counts,Path(maps[name]["map_dir"]),Path("channel_count"))
        beam=data["beam_major"]
        for m in read(Path("xsc_matches.csv")):
            if m["name"]!=name:
                continue
            px,py=data["wcs"].world_to_pixel_values(float(m["ra"]),float(m["dec"]))
            y,x=np.where(data["valid"])
            dist=np.linalg.norm(data["matrix"] @ np.stack([x-px,y-py]),axis=0)
            positions.append(dict(name=name,designation=m["designation"],separation_arcsec=m["separation_arcsec"],
                                  min_selected_pixel_beams=dist.min()/beam))
        for image in (p for p in receipts if p["name"]==name):
            b=image["band"]
            raw,wcs=get_hdu(image["image"])
            flags,_=get_hdu(image["mask"])
            good=np.isfinite(raw)&(flags==0)
            y,x=np.where(good)
            east,north=offsets(wcs,x,y,float(src["ra"]),float(src["dec"]))
            area=abs(np.linalg.det(wcs.pixel_scale_matrix))*3600**2
            limit=3*int(image["width_deg"]*1800/3)
            edges=np.arange(-limit,limit+1,3.)
            u,v=np.meshgrid(edges[:-1]+1.5,edges[:-1]+1.5,indexing="ij")
            light=grid(image,src,edges)
            prior,=[g for g in params if g["name"]==name and g["variant"]==b+"_outer"]
            seed=tuple(float(prior[k]) for k in ("east_arcsec","north_arcsec","q","pa_deg","scale_arcsec"))
            for width in (0,1,2):
                if width==0:
                    f=prior
                else:
                    f=optical_fit(u,v,light,float(prior["outer_cut_arcsec"]),width*beam,seed,b+str(width))
                centre=[float(f[k]) for k in ("east_arcsec","north_arcsec")]
                inc=float(f["inclination_deg"])
                q=float(f["q"])
                pa=float(f["pa_deg"])
                assert int(f["fit_success"]) and 0<inc<85
                rv=ellipse_radius(east,north,*centre,q,pa)
                mm=meta[name,src["team_release"]]
                fit,_=fit_profile(src,data,mm,mm,f,design(src,data,f),True,1.,f["variant"])
                fractions=[]
                for n in range(int(entry["rings"])):
                    pixels=(rv>=n*beam)&(rv<(n+1)*beam)
                    frac=pixels.sum()*area/(math.pi*q*beam**2*(2*n+1))
                    fractions.append(frac)
                    coverage.append(dict(name=name,band=b,inner_mask_beams=width,ring=n+1,
                                         unmasked_area_fraction=frac))
                records.append(dict(name=name,band=b,inner_mask_beams=width,cut_arcsec=f["inner_cut_arcsec"],
                                    scale_arcsec=f["scale_arcsec"],inc_deg=inc,pa_deg=pa,
                                    east=centre[0],north=centre[1],min_coverage=min(fractions),
                                    supported=fit["supported_crossing"],diameter_beams=fit["diameter_beams"],
                                    within_inc_range=int(35<=inc<=75)))
    write(Path("stress.csv"),records)
    write(Path("positions.csv"),positions)
    write(Path("coverage.csv"),coverage)


if __name__=="__main__":
    main()
