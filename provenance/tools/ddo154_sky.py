"""Forward projection of the frozen H I force source. Velocities with --moments or --response or --channels or --angular."""
from pathlib import Path
import json
import re
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

from ddo154_hi_annuli import MAPS,HI_MASS_PER_FLUX,read_map

PA = 226.1
DISTANCE = 4.04
KPC = DISTANCE*1000*np.pi/648000


def axes(east,north,pa):
    s,c = np.sin(np.radians(pa)),np.cos(np.radians(pa))
    return east*s+north*c,east*c-north*s


def vertical(image,step,scale):
    """Rows along projected minor axis. Zero pad both convolution operations."""
    if step<=0 or scale<0 or not np.isfinite([step,scale]).all():
        raise ValueError("Invalid sampling")
    if scale>0:
        # Integrate the two-sided exponential over bins, including the centre.
        j = np.arange(1,int(np.ceil(18*scale/step))+1)
        w = .5*np.exp(-(j-.5)*step/scale)*(-np.expm1(-step/scale))
        kernel = np.r_[w[::-1],-np.expm1(-.5*step/scale),w]
        image = fftconvolve(image,kernel[:,None],mode="same",axes=0)
    return image


def spread(image,step,scale,beam):
    image = vertical(image,step,scale)
    if not np.isfinite(beam).all():
        raise ValueError("Invalid beam")
    major,minor,angle = beam
    if not major>=minor>0:
        raise ValueError("Invalid beam")
    m = int(np.ceil(3*major/step))
    y,x = np.mgrid[-m:m+1,-m:m+1]*step
    a,b = axes(y,x,angle)
    response = np.exp(-4*np.log(2)*((a/major)**2+(b/minor)**2))
    return fftconvolve(image,response/response.sum(),mode="same")


def project(gas,contract,inc,beam,step,x,y,*,profile=None,transfer=False,channels=None):
    height = contract["gas_exp_scaleheight_code"]*64
    c = np.cos(np.radians(inc))
    if not 0<=inc<90 or height<=0:
        raise ValueError("Invalid disc geometry")
    # All scored pixels lie within 315 arcsec. The entire unblurred source
    # and the beam footprint around each scored pixel must fit on this grid.
    extent = max(contract["gas_taper_end_code"]*64/KPC,315+3*beam[0]+2*step)
    n = int(np.ceil(extent/step))
    t = np.arange(-n,n+1)*step
    radius = np.hypot(t[None,:],t[:,None]/c)*KPC/64
    sigma = np.interp(radius,*gas.T)
    lo,hi = (contract["gas_taper_"+s+"_code"] for s in ("start","end"))
    sigma *= np.clip((hi-radius)/(hi-lo),0,1)
    sigma /= c*contract["surface_density_to_code_per_msun_pc2"]*contract["gas_helium_factor"]
    sini = np.sin(np.radians(inc))

    def column(image):
        return vertical(image,step,height*sini/KPC)

    def sample(image):
        return map_coordinates(spread(image,step,0,beam),[n+y/step,n+x/step],
                               order=1,mode="constant",cval=np.nan)

    if profile is None:
        return sample(column(sigma))
    from ddo154_moments import velocity,decompose
    v,width = velocity(radius*64/KPC,t[None,:],sini,profile)
    flux,stats = decompose(sigma,v,width,column,sample)
    if channels is not None:
        from ddo154_channels import forward
        forward(channels,sigma,radius*64/KPC,t[None,:],sini,column,sample,width,v,flux)
    if transfer:
        from ddo154_response import response
        return flux,stats,response(radius*64/KPC,t[None,:],sini,sigma,column,sample,flux)
    return flux,stats


def metrics(data,model):
    if not len(data) or not np.isfinite([data,model]).all() or min(model@model,data@data)<=0:
        raise ValueError("Empty or invalid score")
    gain = (model@data)/(model@model)
    if gain<=0:
        raise ValueError("Nonpositive flux normalization")
    return dict(pixels=len(data),gain=float(gain),
                fixed_rms=float(np.mean((model-data)**2)**.5),
                shape_rms=float(np.mean((gain*model-data)**2)**.5))


def run(folder,moments=False,transfer=False,channels=False,angular=False):
    transfer = transfer or channels or angular
    moments = moments or transfer
    if moments:
        from ddo154_moments import load_profile,read_pair,score
        profile = load_profile(folder.parent/"iorio2017/ddo154_onlinetab.txt")
    if transfer:
        from ddo154_response import compare,library
        forces = library(KPC,np.loadtxt(folder.parent/"iorio2017/ddo154_onlinetab.txt"))
    thin,thick = [json.loads(Path(name).read_text()) for name in ("source_contract.json","thick.json")]
    if (thin["distance_mpc"]!=DISTANCE or thin["gas_exp_scaleheight_code"]!=.2/64
            or thick!=dict(thin,gas_exp_scaleheight_code=.65/64) or thin["gas_helium_factor"]!=1.33):
        raise ValueError("Wrong force source")
    gas = np.loadtxt("hi_profile_code.dat",skiprows=1)
    maps = []
    for file in MAPS:
        path = folder/file
        data,(east,north),pixel,area = read_map(path)
        history = "\n".join(fits.getheader(path)["HISTORY"])
        match = re.search(r"AIPS +CLEAN BMAJ=\s*(\S+) BMIN=\s*(\S+) BPA=\s*(\S+)",history)
        a,b,pa = map(float,match.groups())
        # Jy/beam m/s to projected hydrogen mass per sky pc squared.
        density = data*HI_MASS_PER_FLUX*DISTANCE**2/(1000*area*(1000*KPC)**2)
        if maps:
            np.testing.assert_allclose(east,base_e,atol=1.e-6,rtol=0)
            np.testing.assert_allclose(north,base_n,atol=1.e-6,rtol=0)
        else:
            base_e,base_n = east,north
        maps.append((file,density,(3600*a,3600*b,pa)))
    u,v = axes(base_e,base_n,PA)
    r = np.hypot(u,v/np.cos(np.radians(67.9)))
    support = (r>=105)&(r<315)
    common = support & (maps[0][1]!=0) & (maps[1][1]!=0)
    if common.sum()==0:
        raise ValueError("No common coverage")
    rings = (r[common]-105)//30
    major = abs(u[common])>=r[common]/np.sqrt(2)
    if angular:
        from ddo154_angular import apertures,audit as angular_audit
        selection = apertures(u[common],v[common],rings,pixel)
    rows = []
    for file,data,(a,b,pa) in maps:
        observed = data[common]
        if moments:
            pair = read_pair(folder/file,data!=0,common)
        for inc in (64.,67.9):
            for contract in (thin,thick):
                for angle in (PA-3,PA,PA+3):
                    x,y = axes(base_e[common],base_n[common],angle)
                    for step in (1.5,.75):
                        if angular and (inc!=67.9 or angle!=PA):
                            continue
                        args = gas,contract,inc,(a,b,pa-angle),step,x,y
                        if transfer:
                            model,prediction,mapping = project(*args,profile=profile,transfer=True)
                        elif moments:
                            model,prediction = project(*args,profile=profile)
                        else:
                            model = project(*args)
                        norm = metrics(observed,model)
                        sector = {}
                        for label,subset in (("major",major),("minor",~major)):
                            if not subset.any():
                                raise ValueError("Empty sector")
                            sector[label] = dict(pixels=int(subset.sum()),**{
                                key:float(np.mean((observed[subset]-gain*model[subset])**2)**.5)
                                for key,gain in (("fixed_rms",1.),("shape_rms",norm["gain"]))})
                        ring_rows = []
                        for j in range(7):
                            keep = rings==j
                            if not keep.any():
                                raise ValueError("Empty ring")
                            ring_rows.append(dict(arcsec=120+30*j,pixels=int(keep.sum()),
                                mean_observed=float(observed[keep].mean()),mean_model=float(model[keep].mean()),
                                fixed_rms=float(np.mean((observed[keep]-model[keep])**2)**.5)))
                        rows.append(dict(file=file,beam_arcsec_pa_deg=[a,b,pa],inc_deg=inc,pa_deg=angle,
                                         height_kpc=contract["gas_exp_scaleheight_code"]*64,
                                         pixel_arcsec=step,rings=ring_rows,sectors=sector,**norm))
                        if moments:
                            rows[-1]["kinematics"] = score(pair,prediction,rings,major)
                        if transfer:
                            axis = np.sin(np.radians(67.9))*u[common]/r[common]
                            rows[-1]["response"] = compare(forces,rows[-1]["height_kpc"],mapping,
                                                           pair[0],rings,axis)
                            if angular:
                                rows[-1]["angular"] = angular_audit(selection,pair[0],rings,axis,mapping,
                                                                   rows[-1]["response"],forces[1])
                            if channels and inc==67.9 and angle==PA and step==1.5:
                                payload = rows[-1]["response"],rings,axis,forces[1]
                                project(*args,profile=profile,channels=payload)
    report = dict(scope="Shared VLA data. Projected H I in solar masses per square pc. No likelihood.",
                support_pixels=int(support.sum()),common_pixels=int(common.sum()),cases=rows)
    if angular:
        from ddo154_angular import shared_comparison
        report["common_ring_bias"] = shared_comparison(rows,forces[1],MAPS)
    if transfer and not angular:
        from ddo154_projection_check import audit
        report["bend_check"] = audit(rows,forces[1],MAPS)
    return report


if __name__=="__main__":
    if len(sys.argv)!=2 and sys.argv[2:] not in (["--moments"],["--response"],["--channels"],["--angular"]):
        raise SystemExit("Expected MAP_DIRECTORY [--moments|--response|--channels|--angular]")
    with Path("sky.json").open("x") as f:
        json.dump(run(Path(sys.argv[1]),len(sys.argv)==3,sys.argv[2:]==["--response"],sys.argv[2:]==["--channels"],sys.argv[2:]==["--angular"]),f,indent=2,allow_nan=False)
