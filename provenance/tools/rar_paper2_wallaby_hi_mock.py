"""Conditional H I isophotal-diameter recovery with fixed real image masks."""
import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.optimize import nnls
from scipy.signal import fftconvolve

from rar_paper2_wallaby_hi_radial import (CHANNEL_HZ, OVERSAMPLE, SIGMA_COEFF, design, kernel,
                                         read, read_maps, threshold_crossing)
from rar_paper2_wallaby_optical_geometry import ellipse_radius, offsets, write


def exponential_image(source, data, geometry, diameter_beams):
    """Direct continuous exponential disc evaluated on subpixels before convolution."""
    peak = 8.0
    scale = diameter_beams*data["beam_major"]/(2*np.log(peak))
    qgas = np.cos(np.deg2rad(float(geometry["inclination_deg"])))
    psf, pad = kernel(data)
    ny, nx = data["image"].shape
    x = (np.arange((nx+2*pad)*OVERSAMPLE)+.5)/OVERSAMPLE-pad-.5
    y = (np.arange((ny+2*pad)*OVERSAMPLE)+.5)/OVERSAMPLE-pad-.5
    yy, xx = np.meshgrid(y,x,indexing="ij")
    east,north = offsets(data["wcs"],xx,yy,float(source["ra"]),float(source["dec"]))
    radius = ellipse_radius(east,north,float(geometry["east_arcsec"]),float(geometry["north_arcsec"]),qgas,float(geometry["pa_deg"]))
    field = peak*np.exp(-radius/scale)/qgas
    blurred = fftconvolve(field,psf,mode="same")
    start = pad*OVERSAMPLE
    return blurred[start:start+ny*OVERSAMPLE,start:start+nx*OVERSAMPLE].reshape(ny,OVERSAMPLE,nx,OVERSAMPLE).mean(axis=(1,3))


def main(candidates, audit, geometry_fits, quality, moments, counts, mom_dir, chan_dir):
    names = read(candidates)
    sources = {r["name"]:r for r in read(audit)}
    geom = {r["name"]:r for r in read(geometry_fits) if r["variant"]=="r_outer"}
    source_quality = {(r["name"],r["team_release"]):r for r in read(quality)}
    mom = {r["name"]:r for r in read(moments)}
    chan = {r["name"]:r for r in read(counts)}
    if len(names)!=7:
        raise ValueError("Expected all seven provisional imaging candidates")
    rng = np.random.default_rng(20261217)
    outputs=[]
    for candidate in names:
        source = sources[candidate["name"]]
        geometry = geom[source["name"]]
        quality_row = source_quality[(source["name"],source["team_release"])]
        data=read_maps(source,mom,chan,mom_dir,chan_dir)
        prepared=design(source,data,geometry)
        nodes,matrix,curvature,radius,qgas=prepared
        valid=data["valid"]
        factor=SIGMA_COEFF*(1+float(source["redshift"]))**4/data["beam_area"]
        noise=float(quality_row["rms"])*CHANNEL_HZ*np.sqrt(data["count"][valid])*factor*float(source["calibration_scale"])
        weight=np.sqrt(data["pixel_area"]/data["beam_area"])/noise
        # Nominal correlated image-noise surrogate. True channel correlations
        # and source-finder selection require an independent cube injection.
        beam_sigma_pix=data["beam_major"]/(2.35482*np.sqrt(data["pixel_area"]))
        for truth in (5.,6.,8.,float(candidate["diameter_min_beams"])):
            sky=exponential_image(source,data,geometry,truth)[valid]
            for draw in range(6):
                if draw==0:
                    observed=sky
                else:
                    white=rng.normal(size=data["image"].shape)
                    correlated=gaussian_filter(white,beam_sigma_pix/np.sqrt(2.))
                    perturbation=correlated[valid]
                    perturbation/=np.std(perturbation)
                    observed=sky+noise*perturbation
                for strength in (.3,1.,3.):
                    a=np.vstack((matrix*weight[:,None],curvature*strength/np.median(noise)))
                    b=np.r_[observed*weight,np.zeros(curvature.shape[0])]
                    solution,_=nnls(a,b,maxiter=10*matrix.shape[1]); profile=np.r_[solution,0.]
                    result=threshold_crossing(nodes,profile,radius,valid,qgas,data)
                    result.update(name=source["name"],true_diameter_beams=truth,draw=draw,smoothing=strength,
                                  passes_six_beams=int(result["supported_crossing"] and result["diameter_beams"]>=6))
                    outputs.append(result)
    write(Path("mock_recovery.csv"),outputs)
    for truth in (5.,6.,8.):
        rows=[r for r in outputs if r["true_diameter_beams"]==truth and r["smoothing"]==1 and r["draw"]>0]
        supported=[r for r in rows if r["supported_crossing"]]
        print(truth,"true beams,",sum(r["passes_six_beams"] for r in rows),"/",len(rows),"pass six;",len(supported),"supported")
        if supported:
            print("median recovered minus truth (beams)",float(np.median([r["diameter_beams"]-truth for r in supported])))
    print("Conditional fixed-mask mocks only, not a survey selection function.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("candidates","audit","geometry_fits","quality","moments","counts","mom_dir","chan_dir"):
        parser.add_argument(arg,type=Path)
    main(**vars(parser.parse_args()))
