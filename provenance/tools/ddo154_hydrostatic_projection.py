"""Project DDO 154 hydrostatic gas states onto the actual H I moment maps."""
import argparse
import csv
from itertools import product
import json
from pathlib import Path
import re

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.signal import fftconvolve

from ddo154_cube_noise import inspect
from ddo154_soliton_cube import CENTER, PA, INC, psf

MODELS = ("nfw","qumond","fdm")
INCLINATION_OFFSETS = (-5.,-2.,0.,2.,5.)
STRIPS = (-300.,-240.,-180.,-120.,120.,180.,240.,300.)


def deposit(rho,coords,inc,centre,matrix,shape,kpc_arcsec):
    ijk = np.nonzero(rho>0.)
    weights = np.asarray(rho[ijk],dtype=float)
    base = [coords[i] for i in ijk]
    inv = np.linalg.inv(matrix)/(kpc_arcsec*3600.)
    output = np.zeros(shape[0]*shape[1])
    for sx,sy,sz in product((-1,1),repeat=3):
        major = sx*base[0]
        minor = sy*base[1]*np.cos(inc)+sz*base[2]*np.sin(inc)
        east = major*np.sin(PA)+minor*np.cos(PA)
        north = major*np.cos(PA)-minor*np.sin(PA)
        px = centre[0]+inv[0,0]*east+inv[0,1]*north
        py = centre[1]+inv[1,0]*east+inv[1,1]*north
        i,j = np.floor(px).astype(int),np.floor(py).astype(int)
        fx,fy = px-i,py-j
        if i.min()<0 or j.min()<0 or i.max()+1>=shape[1] or j.max()+1>=shape[0]:
            raise RuntimeError("Projected mass falls outside the actual WCS")
        for ix,iy in product((0,1),repeat=2):
            w = (fx if ix else 1.-fx)*(fy if iy else 1.-fy)*weights
            output += np.bincount((j+iy)*shape[1]+i+ix,weights=w,minlength=output.size)
    np.testing.assert_allclose(output.sum(),8.*weights.sum(),rtol=3.e-12,atol=0.)
    return output.reshape(shape)*(coords[1]-coords[0])**3


def moments(image,axis,mask):
    weight = image[mask]
    x = axis[mask]
    flux = weight.sum()
    if flux<=0.:
        raise RuntimeError("Nonpositive strip flux")
    mean = float(weight@x/flux)
    var = float(weight@(x-mean)**2/flux)
    if var<=0.:
        raise RuntimeError("Nonpositive strip variance")
    return float(flux),mean,np.sqrt(var)


def check_projection():
    coords=(np.arange(3)+.5)*.1
    rho=np.ones((3,3,3))
    result=deposit(rho,coords,INC,(18.,18.),np.diag([.001,.001]),(40,40),.02)
    np.testing.assert_allclose(result.sum(),8.*rho.sum()*.1**3,rtol=1.e-12)


def main(maps,states):
    check_projection()
    metadata = inspect(maps)
    beams = []
    for record in metadata["files"]:
        weight = "NA" if "_NA_" in record["file"] else "R"
        fname = f"DDO154_{weight}_X0_P_R.FITS"
        with fits.open(maps/fname,memmap=True) as h:
            image=np.squeeze(h[0].data).astype(float)
            wcs=WCS(h[0].header).celestial
            history="\n".join(h[0].header["HISTORY"])
            if "PBCOR" not in history:
                raise ValueError("Expected the primary-beam corrected moment map")
            blank_count = re.findall(r"REMAG\s+/NBLANK\s+=\s+(\d+)",history)
            if len(blank_count)!=1 or int(blank_count[0])!=np.count_nonzero(image==0.):
                raise ValueError("Moment-map blank pixels are not registered")
        if image.shape!=(1024,1024):
            raise ValueError("Unregistered moment map geometry")
        matrix=wcs.pixel_scale_matrix
        centre=np.array(wcs.world_to_pixel(CENTER))
        iy,ix=np.indices(image.shape)
        offset=matrix @ np.stack((ix-centre[0],iy-centre[1])).reshape(2,-1)*3600.
        east,north=offset.reshape(2,*image.shape)
        major=east*np.sin(PA)+north*np.cos(PA)
        minor=east*np.cos(PA)-north*np.sin(PA)
        beams.append((weight,image,centre,matrix,major,minor,psf(record["beam_deg"],matrix)))
    if not np.allclose(beams[0][2],beams[1][2],atol=1.e-8,rtol=0.) or not np.allclose(beams[0][3],beams[1][3]):
        raise ValueError("Moment map WCS grids do not share a projection")
    rows=[]
    for model,state in zip(MODELS,states,strict=True):
        with np.load(state) as f:
            rho=f["gas_density_msun_kpc3"]
            coords=f["vertical_coordinate_kpc"]
            v2=f["rotation_squared_kms2"]
        cell=coords[1]-coords[0]
        radial=np.hypot(coords[:,None],coords[None,:])
        invalid=(v2<0.) & (rho>1.e-8*rho.max())
        invalid_fraction=float(rho[invalid].sum(dtype=float)/rho.sum(dtype=float))
        invalid_in=float(rho[invalid & (radial[:,:,None]<=7.638724359561849)].sum(dtype=float)/rho.sum(dtype=float))
        print(model,"negative v2 fractions",invalid_fraction,invalid_in,flush=True)
        for offs in INCLINATION_OFFSETS:
            inc=INC+np.deg2rad(offs)
            image=deposit(rho,coords,inc,beams[0][2],beams[0][3],beams[0][1].shape,4.04*1000*np.pi/648000.)
            for weight,observed,_,_,major,minor,kernel in beams:
                blurred=fftconvolve(image,kernel,mode="same")
                blurred=np.maximum(blurred,0.)
                for strip in STRIPS:
                    window=(abs(major-strip)<=15.) & (abs(minor)<=180.)
                    mask=window & np.isfinite(observed) & (observed!=0.)
                    _,observed_mean,observed_rms=moments(observed,minor,mask)
                    f,model_mean,model_rms=moments(blurred,minor,mask)
                    _,_,rms_complete=moments(blurred,minor,window)
                    rows.append(dict(model=model,beam=weight,inclination_deg=float(np.rad2deg(inc)),
                                     strip_major_arcsec=strip,model_mask_flux_fraction=float(f/blurred[window].sum()),
                                     observed_minor_mean_arcsec=observed_mean,observed_minor_rms_arcsec=float(observed_rms),
                                     model_minor_mean_arcsec=model_mean,model_minor_rms_arcsec=float(model_rms),
                                     model_complete_minor_rms_arcsec=float(rms_complete),
                                     negative_rotation_mass_fraction=invalid_fraction,
                                     negative_rotation_mass_fraction_inside_last_ring=invalid_in))
            print(model,"inclination",np.rad2deg(inc),flush=True)
    with Path("widths.csv").open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("maps",type=Path)
    p.add_argument("states",type=Path,nargs=3)
    args=p.parse_args()
    main(args.maps,args.states)
