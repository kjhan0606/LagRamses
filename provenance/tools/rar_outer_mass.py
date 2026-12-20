"""Measure the baryonic field for resolved MHONGOOSE outer rings without velocities."""
import csv
import json
from collections import defaultdict
from itertools import product
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates
from astropy import units as u
from astropy.coordinates import SkyCoord

from ic1954_blind import (read, stars, axes, positions, open_registered_images, load_maps,
    HI_MASS_PER_FLUX, HELIUM_FACTOR, mass_weights, ALPHA21, UNITS_TIME_S, UNIT_DENSITY, RAYS)
from ddo52_fixed_field import KPC_CM, MSUN_G
from mhongoose_dr3_photometry import co_support, co_map, source_at_centres
from rar_wallaby_mom0_geometry import geometry, ray_support, beam_width


def write(name, rows):
    with open(name+".csv","x") as f:
        out = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def deposit(xy, mass, n, box):
    p = xy*n/box+(n-1)/2
    ij = np.floor(p).astype(int)
    assert ij.min()>=0 and ij.max()+1<n and mass.min()>=0
    x,y = p-ij
    plane = np.zeros((n,n))
    for a,b in product(range(2),repeat=2):
        np.add.at(plane,(ij[0]+a,ij[1]+b),mass*(x if a else 1-x)*(y if b else 1-y))
    np.testing.assert_allclose(plane.sum(),mass.sum(),rtol=1.e-11)
    return plane


def kernels(n,box,heights=(.30,.20)):
    # Average over the two midplane cells. Drop the in-plane constant.
    # Interpolate the vertical sum as a smooth function of log(-lambda_xy).
    lam = 4*np.sin(np.pi*np.arange(n)/n)**2
    den = lam[:,None]+lam[None,:n//2+1]
    den[0,0] = 1.
    grid = np.linspace(np.log(lam[1])-1.e-6,np.log(8)+1.e-6,8192)
    mid = np.zeros(n)
    mid[n//2-1:n//2+1] = .5
    weights = []
    for h in heights:
        dz = box/n/h
        z = np.abs(np.arange(n)-(n-1)/2)-.5
        wt = .5*np.exp(-z*dz)*(-np.expm1(-dz))
        np.testing.assert_allclose(wt.sum(),1.,atol=1.e-13)
        weights.append((fft.fft(wt)*np.conj(fft.fft(mid))).real/n)
    weights = np.array(weights)
    response = np.vstack([(1/(np.exp(g[:,None])+lam))@weights.T for g in np.split(grid,32)])
    values = CubicSpline(grid,response)(np.log(den))
    test = den[::53,::31].ravel()
    direct = (1/(test[:,None]+lam))@weights.T
    np.testing.assert_allclose(values[::53,::31].reshape(-1,2),direct,rtol=1.e-10)
    values[0,0] = 0.
    mass_unit = UNIT_DENSITY*(box*KPC_CM)**3/MSUN_G
    return -4*np.pi*n*values*(box*KPC_CM)/(100*UNITS_TIME_S**2*mass_unit)


def field(plane,kernel,scale,radii):
    n = len(plane)
    phi = fft.irfft2(fft.rfft2(plane)*kernel)
    theta = np.arange(512)*2*np.pi/512
    uv = np.array([np.cos(theta),np.sin(theta)])
    pts = (n-1)/2 + radii[None,:,None]*scale*uv[:,None,:]
    inward = np.zeros(pts.shape[1:])
    for i in range(2):
        def shift(a):
            return np.roll(phi,a,axis=i)
        g = (8*(shift(1)-shift(-1)) - shift(2)+shift(-2))*n/12
        inward -= map_coordinates(g,pts,order=1)*uv[i]
    return np.array([inward.mean(axis=1),inward[:,::8][:,RAYS].mean(axis=(1,2))])


data = Path("/home/kjhan/BackUP/rar/data")
mh = data/"mhongoose"
inp = Path("provenance/results/mhongoose_dr3_screen_inputs")
photos = read(inp/"photometry.csv")+read(Path("eso.csv"))
ref, = json.loads(Path("reference.json").read_text())
audit = {t["galaxy"]:t for t in json.loads(Path("light.json").read_text())}
radii = np.arange(36,325,4)
comb = np.array([[1.,1.,1.],*product((.6,1.4),(.8,1.2),(.5,2.))])
pairs = defaultdict(list)
for t in read(Path("pairs.csv")):
    if t["independent_screen"]==t["stable"]==t["physical"]=="1":
        pairs[t["galaxy"]].append((int(t["a"]),int(t["b"])))
assert {g:len(v) for g,v in pairs.items()}=={"ESO362-G011":91,"NGC1672":946}
prior = {t["id"]:t for t in read(Path("mh_ref.csv"))}
masks = {(t["galaxy"],int(t["r"])):np.array(list(t["usable_with_shift"]))=="1"
         for t in read(Path("masks.csv")) if t["usable_with_shift"]}
grids = [(384,192),(768,192),(1152,288),(1536,192)]
kernel = [kernels(n,box) for n,box in grids]
profiles, scans, counts = [], [], []
for galaxy, group in pairs.items():
    target, = (t for t in read(inp/"targets.csv") if t["galaxy"]==galaxy)
    key = target["id"]
    ngc = galaxy=="NGC1672"
    photo, = (p for p in photos if p["object"]==prior[key]["s4g"])
    D = float(target["distance_mpc"])
    scale = D*1000*u.arcsec.to(u.rad)
    survey = SkyCoord(target["ra"],target["dec"],unit=(u.hourangle,u.deg))
    stellar = SkyCoord(float(photo["ra"]),float(photo["dec"]),unit="deg")
    centre, sky, sm = stars(mh/("dr3_s4g" if ngc else "dr3_eso362"),photo,D,restore_edges=True)[:3]
    np.testing.assert_allclose(sm.sum(),audit[galaxy]["stellar"]["mass_msun"],rtol=1.e-10)
    folder = mh/"dr3_r05"/key
    manifest = {t["fits_name"]:t for t in read(inp/"files.csv") if t["id"]==key}
    image,labels,pb,hdr,wcs = open_registered_images(folder,manifest)
    major, minor = [float(hdr[k])*3600 for k in ("BMAJ","BMIN")]
    valid = np.isfinite(image)&(image>0)&np.isfinite(pb)&(pb>0)
    label,_ = source_at_centres(labels,valid,wcs,(survey,stellar),major)
    assert label==int(prior[key]["source"])
    component,q0,pa0,_ = geometry(np.where(valid&(labels==label),image,0.),wcs,survey)
    hi,flux,_ = load_maps(folder,"r05_t00",distance_mpc=D,source_label=label)
    hm = flux*HI_MASS_PER_FLUX*D**2
    trials = dict(hi=(q0,pa0),infrared=(1-float(photo["ellip1_25p5"]),float(photo["pa1_25p5"])%180))
    if ngc:
        ph = ref["geometries"]["phangs_geometry"]
        trials["phangs"] = (ph["q"],ph["pa_deg"])
        files = [data/"phangs_alma/ngc1672"/("ngc1672_12m+7m+tp_co21_broad_"+k+".fits") for k in ("mom0","emom0")]
        _,co_good,wc = co_support(files)
        co,_ = co_map(files[0])
        y,x = np.nonzero(co_good&(co!=0))
        area = abs(np.linalg.det(wc.pixel_scale_matrix))*(3600*scale*1000)**2
        co_sky = wc.pixel_to_world(x,y)
    common = np.ones((len(radii),11),bool)
    worst = 0.
    results = []
    for frame,(q,pa) in trials.items():
        for anchor,dq,dp in product((survey,stellar),(-.05,0,.05),(-5.,0.,5.)):
            axis = min(1.,q+dq)
            common &= ray_support(component,wcs,anchor,axis,(pa+dp)%180,radii)
            worst = max(worst,beam_width(major,minor,float(hdr["BPA"]),(pa+dp)%180,axis)[0].max())
        rot = axes(np.rad2deg(np.arccos(q)),pa)
        sx,hx = [positions(t,centre,rot) for t in (sky,hi)]
        parts = [(sx,sm),(hx,HELIUM_FACTOR*mass_weights(hx,hm))]
        if ngc:
            cx = positions(co_sky,centre,rot)
            parts.append((cx,mass_weights(cx,ALPHA21*area*co[y,x].astype(float))))
        for (n,box),mat in zip(grids,kernel):
            fields = np.zeros((3,2,len(radii)))
            for j,(xy,mass) in enumerate(parts):
                plane = deposit(xy*scale,mass,n,box)
                fields[j] = field(plane,mat[:,:,int(j>0)],n*scale/box,radii)
            if ngc and n==384:
                old, = (t for t in read(Path(frame+".csv")) if int(t["mesh"])==384 and t["case"]=="measured"
                        and float(t["stellar_offset"])==float(t["concentration_offset"])==0.)
                rr = [120,152,184]
                np.testing.assert_allclose(fields[:,1].sum(axis=0)[np.searchsorted(radii,rr)],
                        [float(old[f"b_{i}_ms2"]) for i in rr],rtol=1.e-8,atol=0)
            for ir,r in enumerate(radii):
                profiles.append(dict(galaxy=galaxy,frame=frame,n=n,box=box,r=r,
                                stars=fields[0,0,ir],hi_he=fields[1,0,ir],co=fields[2,0,ir],
                                rays=fields[:,1,ir].sum()))
            results.append(comb@fields[:,0])
            print(galaxy,frame,n,box,flush=True)
    common &= common[:,::-1].copy()
    vals = np.array(results).reshape(len(trials),len(grids),len(comb),-1)
    for a,b in group:
        i,j = np.searchsorted(radii,[a,b])
        rays = masks[galaxy,a]&masks[galaxy,b]
        for t in (i,j):
            rays &= common[t-1:t+2].all(axis=0)
        supported = int(rays.sum()>=7 and rays[5] and b-a>=2*worst)
        def mismatch(x,y):
            return np.where((x>0)&(y>0),np.abs(np.log10(np.maximum(y,1.e-30)/np.maximum(x,1.e-30))),np.inf)
        delta = mismatch(vals[...,i],vals[...,j])
        perturb = max(mismatch(vals[...,i+k],vals[...,j+k]).max() for k in (-1,0,1))
        scans.append(dict(galaxy=galaxy,a=a,b=b,a_kpc=a*scale,b_kpc=b*scale,rays=rays.sum(),beam=worst,
                          supported=supported,hi=delta[0,-1,0],hi_box=delta[0].max(),
                          nominal=delta[:,:,0].max(),box=delta.max(),shifted=perturb))
    for mode in ("all","joint"):
        subset = [t for t in scans if t["galaxy"]==galaxy and (mode=="all" or t["supported"])]
        for test in ("hi","hi_box","nominal","box","shifted"):
            best = min(subset,key=lambda t:t[test],default=None)
            counts.append(dict(galaxy=galaxy,mask=mode,test=test,pairs=len(subset),matches=sum(t[test]<=.03 for t in subset),
                              best=best[test] if best else "",a=best["a"] if best else "",b=best["b"] if best else ""))
write("counts",counts)
write("scans",scans)
write("profiles",profiles)
print("OUTER_MASS_VERIFIED")
