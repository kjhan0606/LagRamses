"""SkyMapper g,z exploratory disc shapes and H I overlay. No photometric masses."""
import json
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import binned_statistic_2d
from rar_paper2_wallaby_optical_geometry import (
    angle_difference, offsets, optical_fit, read, seed_geometry, verified, write)
from rar_paper2_wallaby_hi_radial import read_maps, design, fit_profile


def keyed(name):
    rows = read(Path(name+".csv"))
    table = {r["name"]:r for r in rows}
    assert len(rows)==len(table)
    return table


def get_hdu(product):
    with fits.open(verified(Path("opt")/product["file"],product),memmap=False) as hdus:
        hdu = next(h for h in hdus if h.data is not None and h.data.ndim==2)
        return hdu.data.copy(),WCS(hdu.header).celestial


def grid(row,src,edges):
    image,wcs = get_hdu(row["image"])
    flags,_ = get_hdu(row["mask"])
    assert image.shape == flags.shape and list(image.shape)==row["shape"]
    area = abs(np.linalg.det(wcs.pixel_scale_matrix))*3600**2
    assert .18<area<.35
    iy,ix = np.where((flags==0)&np.isfinite(image))
    east,north = offsets(wcs,ix,iy,float(src["ra"]),float(src["dec"]))
    bins = (edges,edges)
    cells = binned_statistic_2d(east,north,image[iy,ix],statistic="median",bins=bins).statistic
    count = np.histogram2d(east,north,bins=bins)[0]
    cells[count*area<4.5] = np.nan
    return cells


def hint_for(src,matches):
    nearby = [m for m in matches if m["name"]==src["name"]]
    if len(nearby)!=1 or float(nearby[0]["separation_arcsec"])>45:
        return None
    m=nearby[0]
    east = (float(m["ra"])-float(src["ra"]))*3600*math.cos(math.radians(float(src["dec"])))
    north = (float(m["dec"])-float(src["dec"]))*3600
    values = (east,north,float(m["k_ba"] or "nan"),float(m["k_phi"] or "nan"))
    return values if np.isfinite(values).all() else None


def geometry(grids,x,y,src,radius,images,matches):
    fits_out = []
    for band in "gz":
        initial = seed_geometry(x,y,grids[band],radius,hint_for(src,matches))
        cut = max(3*images[band]["metadata_fwhm"],3.)
        f = optical_fit(x,y,grids[band],radius,cut,initial,band+"_full")
        seed = tuple(f[k] for k in ("east_arcsec","north_arcsec","q","pa_deg","scale_arcsec"))
        outer = optical_fit(x,y,grids[band],radius,max(cut,.5*f["scale_arcsec"]),seed,band+"_outer")
        for model in (f,outer):
            # The inherited fitter works on any intensity units with a free background.
            model["background_image_units"]=model.pop("background_nmgy_arcsec2")
            model.update(name=src["name"],hint=int(hint_for(src,matches) is not None))
            fits_out.append(model)
    return fits_out


def gas_fits(src,meta,data,models):
    fits_out=[]
    for g in models:
        prep = design(src,data,g)
        settings = [(True,1.,g["variant"])]
        if g["variant"]=="z_outer":
            settings += [(True,.3,"weak"),(True,3.,"strong"),(False,1.,"uncorrected")]
        for correct,strength,label in settings:
            fit,_=fit_profile(src,data,meta,meta,g,prep,correct,strength,label)
            fits_out.append(fit)
        del prep
    return fits_out


def panel(ax,name,images,x,y,grids,data,src,models):
    limit=max(abs(x[:,0]))+1.5
    if grids:
        band="z" if "z" in grids else "g"
        signal = grids[band]
        outer = signal[np.hypot(x,y)>.75*limit]
        sky = np.nanmedian(outer)
        noise = 1.4826*np.nanmedian(abs(outer-sky))
        scaled = np.arcsinh((signal-sky)/max(noise,1e-6))
        ax.imshow(scaled.T,origin="lower",extent=(-limit,limit,-limit,limit),
                  cmap="gray_r",vmin=-1.4,vmax=4.1,interpolation="nearest")
    else:
        band="missing"
    sigma = (data["image"]*2.12*(1+float(src["redshift"]))**4 /
             data["beam_area"]*float(src["calibration_scale"]))
    ax.contour(data["east"],data["north"],np.where(data["valid"],sigma,np.nan),
               levels=[1,5],colors=["#0785bf","#093c9d"],linewidths=.65)
    for f in models:
        if not f["variant"].endswith("outer"):
            continue
        angle = np.deg2rad(f["pa_deg"])
        dist = np.array([-1.,1.])*min(.65*limit,3*f["scale_arcsec"])
        ax.plot(f["east_arcsec"]+dist*np.sin(angle),f["north_arcsec"]+dist*np.cos(angle),
                color="#b72400" if f["variant"]=="z_outer" else "#008445",lw=1.3)
    ax.plot(0,0,marker="+",ms=6,color="black")
    ax.set(xlim=(limit,-limit),ylim=(-limit,limit),aspect="equal",xticks=[],yticks=[])
    ax.text(.03,.97,name.split()[1]+"   "+band,transform=ax.transAxes,va="top",
            bbox=dict(fc="white",ec="none",alpha=.9,pad=1))
    ax.plot([limit*.9,limit*.9-60],[-limit*.9]*2,color="black",lw=2)


def main():
    srcs=keyed("merged_audit")
    maps,counts=keyed("merged_manifest"),keyed("manifest")
    matches=read(Path("xsc_matches.csv"))
    meta={(r["name"],r["team_release"]):r for r in read(Path("source_metadata.csv"))}
    pre={k:v for k,v in keyed("audit").items() if v["dr10"]=="0"}
    receipts=json.loads(Path("opt/images.json").read_text())["results"]
    assert len(pre)==17 and len(receipts)==34
    assert sorted((p["name"],p["band"]) for p in receipts)==sorted((n,b) for n in pre for b in "gz")
    output,models_out,fits_out=[],[],[]
    plt.rcParams.update({"font.size":10,"pdf.fonttype":42})
    for i,(name,prior) in enumerate(pre.items()):
        if i%9==0:
            fig,axes=plt.subplots(3,3,figsize=(11,11))
            fig.subplots_adjust(left=.01,right=.99,bottom=.01,top=.99,hspace=0,wspace=0)
        src=srcs[name]
        images={p["band"]:p for p in receipts if p["name"]==name and p["status"]=="downloaded"}
        data=read_maps(src,maps,counts,Path(maps[name]["map_dir"]),Path("channel_count"))
        limit=3*int(min([p["width_deg"]*1800 for p in images.values()] or [180])/3)
        edges=np.arange(-limit,limit+1,3.)
        x,y=np.meshgrid(edges[:-1]+1.5,edges[:-1]+1.5,indexing="ij")
        grids={b:grid(p,src,edges) for b,p in images.items()}
        beam=data["beam_major"]
        radius=min(.5*float(src["mask_span_beams"])*beam,.9*limit)
        row=dict(name=name,bands="".join(sorted(images)),gas_only_rings=prior["rings"],
                 gas_only_angle_window=prior["inc_window"],status="incomplete_images",detail="")
        output.append(row)
        models=[]
        try:
            if len(grids)==2:
                row["status"]="geometry_unresolved"
                models=geometry(grids,x,y,src,radius,images,matches)
                models_out.extend(models)
                inc=[f["inclination_deg"] for f in models]
                pa=max(angle_difference(a["pa_deg"],b["pa_deg"]) for a in models for b in models)
                centre=max(math.hypot(a["east_arcsec"]-b["east_arcsec"],a["north_arcsec"]-b["north_arcsec"])
                           for a in models for b in models)/beam
                row.update(inc_min=min(inc),inc_max=max(inc),pa_spread=pa,centre_spread_beams=centre,
                           fits_ok=sum(f["fit_success"] for f in models),
                           min_scale_arcsec=min(f["scale_arcsec"] for f in models),
                           inclination_window=int(min(inc)>=35 and max(inc)<=75))
                if row["fits_ok"]==4:
                    row["status"]="gas_unsupported"
                    hf=gas_fits(src,meta[name,src["team_release"]],data,models)
                    fits_out.extend(hf)
                    support=[v["diameter_beams"] for v in hf if v["supported_crossing"]]
                    row.update(status="measured",supported=len(support),
                               rings=int(min(support)//2) if len(support)==7 else "",
                               min_diameter=min(support) if len(support)==7 else "")
        except (ValueError,RuntimeError,FloatingPointError) as exc:
            row["detail"]=str(exc)
        panel(axes.flat[i%9],name,images,x,y,grids,data,src,models)
        if i%9==8 or i==16:
            for ax in list(axes.flat)[i%9+1:]:
                ax.axis("off")
            for fmt in ("png","pdf"):
                fig.savefig(f"sheet_{i//9+1}.{fmt}",dpi=130)
            plt.close(fig)
        print(name,row["status"],row.get("rings"),flush=True)
    write(Path("comparison.csv"),output)
    write(Path("optical.csv"),models_out)
    write(Path("hydrogen.csv"),fits_out)
    assert models_out and fits_out


if __name__=="__main__":
    main()
