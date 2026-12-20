"""Spatial cross-check using only WALLABY integrated brightness at two resolutions."""
import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

sys.path.insert(0,".")
from rar_wallaby_mom0_geometry import axes, geometry


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def write(path,rows):
    with open(path,"x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(row, folder, centre):
    name = row["file"]
    assert Path(name).name==name and name.endswith("_mom0.fits")
    path = Path(folder)/name
    assert path.stat().st_size==int(row["bytes"])
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row["sha256"]
    maps[str(path)] = row["sha256"]
    im,h = fits.getdata(path,header=True)
    im = im.squeeze().astype(float)
    assert im.ndim==2 and h["BUNIT"].lower().replace(" ","")=="jy/beam*hz"
    major,minor = [3600.*float(h[t]) for t in ("BMAJ","BMIN")]
    R = axes(float(h["BPA"]))
    cov = R.T@np.diag([major**2,minor**2])@R/(8*np.log(2))
    w = WCS(h).celestial
    area = abs(np.linalg.det(w.pixel_scale_matrix))*3600**2
    y,x = np.indices(im.shape)
    world = w.pixel_to_world(x,y).transform_to(centre.skyoffset_frame())
    xy = np.column_stack((world.lon.arcsec.ravel(),world.lat.arcsec.ravel()))
    return im/(2*np.pi*np.sqrt(np.linalg.det(cov))),xy,cov,area,w,major,minor


def kernel(coarse, fine, cov, pixel):
    # Elliptical Gaussian difference beam on the actual sky coordinates.
    L = np.linalg.cholesky(cov)
    a,b = [np.linalg.solve(L,x.T).T for x in (coarse,fine)]
    d = cKDTree(a).sparse_distance_matrix(cKDTree(b),5.,output_type="coo_matrix")
    weights = np.exp(-.5*d.data**2)*pixel/(2*np.pi*np.linalg.det(L))
    A = csr_matrix((weights,(d.row,d.col)),shape=d.shape)
    norm = A@np.ones(len(fine))
    assert np.median(norm)>.99 and np.max(norm)<1.01
    return A,norm


def run(row,source="observed",turn=1.):
    name = row["name"]
    print(name,flush=True)
    src, = [r for r in read("screen.csv") if r["name"]==name and r["s4g"]==row["s4g"]]
    hi, = [r for r in read("high.csv") if r["name"]==name]
    centre = SkyCoord(float(src["ra"])*u.deg,float(src["dec"])*u.deg)
    data = Path("/home/kjhan/BackUP/rar/data/wallaby")
    low,x,C,ac,w,bmaj,bmin = load(row,data/"dr2_standard_mom0",centre)
    high,y,H,ah,_,hmaj,hmin = load(hi,data/"dr2_mom0",centre)
    assert 25<bmaj<35 and 9<hmaj<17 and ac>ah
    main,q,pa,share = geometry(low,w,centre)
    def disc(xy):
        X,Y = axes(pa)@xy.T
        rad = np.hypot(X,Y/q)/bmaj
        return rad,X/bmaj/np.maximum(rad,1.e-9)
    r,c = disc(x)
    s,u0 = disc(y)
    # Build the radial starting profile from the coarse map alone.
    sel = main.ravel() & (r<5.)
    bins = (r[sel]*2).astype(int)
    centers = (np.arange(10)+.5)/2
    count = np.bincount(bins,minlength=10)
    avg = np.bincount(bins,weights=low.ravel()[sel],minlength=10)/np.maximum(1,count)
    profile = np.interp(s,centers[count>0],avg[count>0])
    profile[s>5.5] = 0.
    A,norm = kernel(x[sel],y,C-H,ah)
    assert np.isfinite(A.data).all()
    full = norm>.995
    A = A[full]
    D = low.ravel()[sel][full]
    rad,cosine = r[sel][full],c[sel][full]
    assert len(D)>40 and D.min()>0
    profile *= D.sum()/(A@profile).sum()
    h = np.where(np.isfinite(high)&(high>0),high,0.).ravel()
    target = A@h
    coverage = A@(h>0).astype(float)
    # Measured high-resolution intensities are only used for evaluation.
    # They are already beam-smoothed, so these are spatial proxies.
    probe = 100.*np.tanh(s/turn)*u0
    def velocity(z):
        return (A@(z*probe))/np.maximum(A@z,1.e-100)
    reference = velocity(h)
    scale = D.sum()/target.sum()
    mismatch = np.linalg.norm(target*scale-D)/np.linalg.norm(D)
    if source=="matched":
        # Replace only the input image to the multiplicative update.
        # Use the same prior, fitting pixels and final weights for both.
        fit = scale*target
    else:
        assert source=="observed"
        fit = D
    metrics.append(dict(source=source,turn=turn,name=name,s4g=row["s4g"],coarse_major=bmaj,coarse_minor=bmin,
                        fine_major=hmaj,fine_minor=hmin,q=q,pa=pa,positive_main_share=share,
                        full_kernel_pixels=len(D),low_to_smoothed_ratio=scale,relative_residual=mismatch))
    bins = np.floor(s*2).astype(int)
    base = np.bincount(bins,weights=profile)
    for method in ("free","annular"):
        z = profile.copy()
        for it in range(9):
            pred = A@z
            assert pred.min()>0
            if it in (0,1,4,8):
                value = velocity(z)
                np.testing.assert_allclose((D/pred)*pred,D,rtol=1.e-12)
                for min_cov in (.5,.8):
                    used = (rad<3.) & (coverage>=min_cov)
                    assert np.all(target[used]>0) and used.sum()>10
                    wt = D[used]
                    error = value[used]-reference[used]
                    rms = np.sqrt(np.average(error**2,weights=wt))
                    rows.append(dict(source=source,turn=turn,name=name,s4g=row["s4g"],scheme=method,iteration=it,
                        coverage_min=min_cov,pixels=used.sum(),flux_share=wt.sum()/D[rad<3].sum(),
                        coarse_residual=np.linalg.norm(pred-fit)/np.linalg.norm(fit),rms_kms=rms))
                    for j in range(3):
                        mask = used & (rad>=j) & (rad<j+1)
                        if mask.sum()<6:
                            continue
                        wts = D[mask]
                        dx = cosine[mask]-np.average(cosine[mask],weights=wts)
                        if np.average(dx**2,weights=wts)<.05 or cosine[mask].min()>=0 or cosine[mask].max()<=0:
                            continue
                        dipole = wts*dx/np.dot(wts,dx**2)
                        np.testing.assert_allclose(dipole.sum(),0.,atol=1.e-10)
                        rings.append(dict(source=source,turn=turn,name=name,s4g=row["s4g"],scheme=method,iteration=it,
                            coverage_min=min_cov,ring=j+1,pixels=mask.sum(),
                            reference_kms=dipole@reference[mask],predicted_kms=dipole@value[mask],
                            change_kms=dipole@(value-reference)[mask]))
            if it==8:
                break
            correction = 1.+(ac/ah)*(A.T@(fit/pred-1.))
            assert correction.min()>0
            z = z*correction
            if method=="annular":
                sums = np.bincount(bins,weights=z)
                z *= (base/np.maximum(sums,1.e-100))[bins]
                np.testing.assert_allclose(np.bincount(bins,weights=z),base,rtol=1.e-10)


def coordinates():
    names = {"J124350":("NGC4653","12h43m50.9205045168s -00d33m40.575860064s"),
             "J124531":("NGC4668","12h45m31.941s -00d32m02.36s")}
    cat = read("morphology.csv")
    assert len(cat)==80
    sky = SkyCoord([float(x["ra"]) for x in cat]*u.deg,[float(x["dec"]) for x in cat]*u.deg)
    output = []
    for key,(ngc,pos) in names.items():
        src, = [x for x in read("DR1_targets.csv") if key in x["name"]]
        entry, = [x for x in read("DR1_mom.csv") if src["name"]==x["name"] and x["team_release"]==src["team_release"]]
        hi = SkyCoord(float(src["ra"])*u.deg, float(src["dec"])*u.deg)
        delta = hi.separation(SkyCoord(pos)).arcsec
        assert delta<12.
        folder = "/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_map_transfer_1795190/DR1_images"
        *_,major,minor = load(entry,folder,hi)
        np.testing.assert_allclose(major,float(src["beam_major_arcsec"]),atol=1.e-7)
        sep = hi.separation(sky).deg
        output.append(dict(name=src["name"],ngc=ngc,ra=src["ra"],dec=src["dec"],
                      simbad_position=pos,offset_arcsec=delta,bmaj_arcsec=major,bmin_arcsec=minor,
                      nearest_dr2h=cat[np.argmin(sep)]["name"],distance_deg=sep.min(),
                      within_3arcmin=int(np.count_nonzero(sep<=.05))))
    write("identities.csv",output)


metrics,rows,rings,maps = [],[],[],{}
coordinates()
for source in ("observed","matched"):
    for turn in (1.,.5,2.):
        for record in read("low.csv"):
            run(record,source,turn)
        if turn==1. and source=="observed":
            for original,new in (("original.csv",rows),("original_rings.csv",rings)):
                old = read(original)
                assert len(old)==len(new)
                for r1,r2 in zip(old,new,strict=True):
                    for k,v in r1.items():
                        if isinstance(r2[k],str):
                            assert r2[k]==v
                        else:
                            np.testing.assert_allclose(float(v),r2[k],atol=1.e-10,rtol=1.e-10)
assert len(metrics)==18 and len(rows)==288 and len(maps)==8
for a,b in zip(rows[:144],rows[144:],strict=True):
    assert (a["name"],a["scheme"],a["iteration"])==(b["name"],b["scheme"],b["iteration"])
    if a["iteration"]==0:
        assert a["rms_kms"]==b["rms_kms"]
with open("maps.sha256","x") as f:
    for path,digest in sorted(maps.items()):
        f.write(digest+"  "+path+"\n")
write("transfer.csv",rows)
write("rings.csv",rings)
print("MATCHED_MOM0_VERIFIED")
