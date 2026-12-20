"""Refit NGC 5088 stellar and H I profiles at the photometric inclinations."""
import json
import os
from pathlib import Path

import numpy as np
from astropy.io import fits
from rar_paper2_wallaby_optical_geometry import ellipse_radius, read, write
from rar_paper2_wallaby_hi_radial import design, fit_profile, read_maps
from rar_paper2_wallaby_force import solve
from rar_p2_s4g_force import (target, NAME, F10, ARCSEC, KPC_M, annuli, contrasts, stats, N, DRAWS,
                              FlatLambdaCDM, H, OM, OB, distance_draws, halo_draws, nfw_speed_squared)

src = target("merged_audit")[NAME]
beam = float(src["beam_major_arcsec"])
orig = json.loads(Path("summary.json").read_text())
fixed = orig["geometry"]
cases = {"P3": dict(fixed,q=orig["axis_ratio"])}
for row in read(Path("shapes.csv")):
    if row["target"]==NAME.split()[-1] and int(row["supported"]):
        key = row["band"]+row["zone"]
        cases[key] = dict(fixed,variant=key,q=float(row["q"]),pa_deg=float(row["pa"]),
                          inclination_deg=float(row["inc"]))
assert set(cases)=={"P3","IR0","IR1","z0","z1","g1"}
im,hdr = fits.getdata("NGC5088.phot.1.fits",header=True)
mask = fits.getdata("NGC5088.1.final_mask.fits")
valid = (mask==0)&np.isfinite(im)&(im!=0)
assert hdr["BUNIT"].strip()=="MJy/sr" and mask.shape==im.shape
ellip,theta,cx,cy = np.genfromtxt("NGC5088.1fx2a_noclean_fin.dat",usecols=(5,7,9,11),
                                     missing_values="INDEF",filling_values=np.nan).T
i = np.flatnonzero(np.isfinite(ellip+theta+cx+cy)&np.isclose(1-ellip,orig["axis_ratio"]))[0]
dy,dx = np.nonzero(valid)
light = im[dy,dx].astype(float)
dx = dx-cx[i]+1
dy = dy-cy[i]+1
cd = 3600*np.array([[hdr["CD1_1"],hdr["CD1_2"]],[hdr["CD2_1"],hdr["CD2_2"]]])
east,north = cd@np.vstack((dx,dy))
radi = {k:ellipse_radius(east,north,0.,0.,g["q"],g["pa_deg"])/beam for k,g in cases.items()}
r = radi["P3"]
t = np.deg2rad(theta[i])
check = np.hypot(-dx*np.sin(t)+dy*np.cos(t),(dx*np.cos(t)+dy*np.sin(t))/orig["axis_ratio"])
np.testing.assert_allclose(check*orig["pixel_arcsec"]/beam,r,rtol=1.e-6,atol=1.e-6)
sky_ring = (r>=12)&(r<14)
sector = np.floor((np.arctan2(east,north)%(2*np.pi))*8/(2*np.pi))
sky_samples = np.array([np.median(light[sky_ring&(sector==j)]) for j in range(8)])
sky = np.median(sky_samples)
scatter = 1.4826*np.median(abs(sky_samples-sky))
assert np.isfinite(sky+scatter) and scatter>0
print("sky",sky,scatter,flush=True)
# Area times the mean unmasked intensity in each elliptical aperture.
# The common angular area factor cancels in the ratios below.
area = np.diff(np.arange(21.)**2)
raw,coverage = {},{}
for key,g in cases.items():
    sel = radi[key]<N
    idx = np.floor(2*radi[key][sel]).astype(int)
    count = np.bincount(idx,minlength=20)
    raw[key] = np.bincount(idx,weights=light[sel],minlength=20)/count
    coverage[key] = count*abs(np.linalg.det(cd))/(np.pi*(beam/2)**2*area*g["q"])
    assert coverage[key].min()>.7
    print(key, "min raw",raw[key].min(),"coverage",coverage[key].min(),flush=True)

meta = target("source_metadata")[NAME]
mom, count = target("merged_manifest"),target("manifest")
assert mom[NAME]["file"].endswith("_mom0.fits") and count[NAME]["file"].endswith("_chan.fits")
maps = read_maps(src,mom,count,Path(mom[NAME]["map_dir"]),Path("channel_count"))
geometry, photometry, profiles = [], [], {}
for key,g in cases.items():
    prep = design(src,maps,g)
    result, profiles[key] = fit_profile(src,maps,meta,meta,g,prep,True,3.,"nominal")
    geometry.append(dict(key=key,pa=g["pa_deg"],stellar_q=g["q"],**result))
    print("gas",key,result["supported_crossing"],flush=True)
    del prep
write("geometry.csv",geometry)

def rebin(key,ml,variant):
    ref = annuli(beam,ml,20)
    sigma = np.array([p["sigma_star_p50"] for p in ref])
    b = sky+scatter*{"main":0,"gas_only":0,"direct":0,"sky_hi":1,"sky_lo":-1}[variant]
    assert np.min(raw[key])>b
    if variant in ("main","gas_only"):
        assert np.min(raw["P3"])>b
        ratio = cases[key]["q"]/orig["axis_ratio"]*(raw[key]-b)/(raw["P3"]-b)
        normalization = (sigma*ratio@area)/(sigma@area)
        new = sigma*ratio/normalization if variant=="main" else sigma
    else:
        # Use the new unmasked light per area directly, fixing the enclosed P3 flux.
        # The old aperture has negative outer light under the high background.
        # Its flux ratio is undefined there. Never clip a bin or divide by that flux.
        intensity = raw[key]-b
        normalization = (intensity@area)/(sigma@area)
        new = intensity/normalization
        ratio = [None]*len(sigma)
    np.testing.assert_allclose(new@area,sigma@area,rtol=1.e-12)
    if key=="P3":
        np.testing.assert_allclose(new,sigma,rtol=1.e-12)
    for j,p in enumerate(ref):
        p["sigma_star_p50"] = new[j]
        photometry.append(dict(key=key,ml=ml,variant=variant,outer=p["outer_arcsec"],sky=b,
                               raw=raw[key][j],old_raw=raw["P3"][j],fraction=coverage[key][j],flux_ratio=ratio[j],
                               norm=normalization,old=sigma[j],new=new[j]))
    return ref
cat, = [r for r in read(Path("s4g.csv")) if r["object"]=="NGC5088"]
da,_,_ = distance_draws(src,{"group_pgc":""},{},np.random.default_rng(5088),
                         FlatLambdaCDM(H0=100*H,Om0=OM,Ob0=OB),{})
logm,_,abundance = np.loadtxt("hmf.csv",delimiter=",",skiprows=1).T
angles = (np.arange(N)+.5)*beam
radius = da[:,None]*1000*angles/ARCSEC
mat = contrasts(angles)
source = dict(src,full_stellar_annuli=N,supported_radius_arcsec=12*beam)
old = read(Path("oldfields.csv"))
prior = read(Path("oldlocal.csv"))
meshes = {"base":(256,.125),"small":(128,.125),"fine":(256,.0625)}
gravity,local = [],[]
for ml in (.5,.7):
    rng = np.random.default_rng(50881)
    mstar = ml*3631*10**(-.4*float(cat["mag1"]))/F10*(da*1.e5)**2
    halo,_ = halo_draws(mstar,logm,abundance,rng,.15)
    c = 10**(.905-.101*np.log10(halo*H/1.e12)+.11*rng.standard_normal(DRAWS))
    dark,_ = nfw_speed_squared(halo,c,radius)
    for key,g in cases.items():
        variants = ["main"]
        if key.startswith("IR"):
            variants += ["gas_only","direct","sky_hi","sky_lo"]
        for variant in variants:
            stars = rebin(key,ml,variant)
            for mesh,(n,dx0) in meshes.items():
                if mesh!="base" and (variant!="main" or key not in ("IR0","IR1","P3")):
                    continue
                details = dict(key=key,ml=ml,variant=variant,mesh=mesh)
                fields = solve(stars,profiles[key],source,str(ml),(n,dx0,.2,.1,1.),int(os.environ["SLURM_CPUS_PER_TASK"]))
                gb,gq = np.array([[p["g_baryon_m_s2"],p["g_qumond_m_s2"]] for p in fields]).T
                gn = gb+dark*1.e6/(radius*KPC_M)
                assert np.all(gb>0) and np.all(gn>0) and np.all(gq>0)
                vq,vn = [np.sqrt(gacc*radius*KPC_M/1.e6) for gacc in (gq,gn)]
                project = np.sin(np.deg2rad(g["inclination_deg"]))
                cq = mat@np.log10(gq)
                cn = np.log10(gn)@mat.T
                diff = cq-cn
                if key=="P3":
                    def select(table):
                        return [p for p in table if float(p["ml"])==ml and p["gas"]=="strong" and p["case"]==mesh]
                    for col,arr in (("g_baryon_m_s2",gb),("g_qumond_m_s2",gq)):
                        np.testing.assert_allclose(arr,[float(p[col]) for p in select(old)],atol=1.e-21,rtol=1.e-9)
                    np.testing.assert_allclose(np.median(diff,axis=0),
                                               [float(p["gap_dex_p50"]) for p in select(prior)],atol=1.e-10)
                    if mesh=="base":
                        base_g,base_v,base_diff = gb,vq*project,diff
                for j,a in enumerate(angles):
                    gravity.append(dict(**details,ring=j+1,arcsec=a,gb=gb[j],gq=gq[j],
                                        dlogbar=np.log10(gb[j]/base_g[j]),
                                        qlos=np.median(vq[:,j]*project),nlos=np.median(vn[:,j]*project),
                                        shifted=np.median(vq[:,j]*project-base_v[:,j]),
                                        gap=np.median((vq[:,j]-vn[:,j])*project)))
                for j in range(N-2):
                    local.append(dict(**details,ring=j+2,arcsec=angles[j+1],cq=cq[j],
                                      **stats("cn",cn[:,j]),**stats("gap",diff[:,j]),
                                      **stats("shift",diff[:,j]-base_diff[:,j]),
                                      fraction_gt_zero=np.mean(diff[:,j]>0)))
                print(key,ml,variant,mesh,np.median(diff[:,1]),flush=True)
assert len(gravity)==400 and len(local)==320
write("gravity.csv",gravity)
write("photometry.csv",photometry)
write("contrasts.csv",local)
write("ring3.csv",[r for r in local if r["ring"]==3])
print("IR5088_VERIFIED")
