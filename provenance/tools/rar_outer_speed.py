"""Forward predictions from full QUMOND, local RAR and luminosity-based NFW controls."""
import hashlib
from itertools import product
from pathlib import Path
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from masskernel import (read, write, stars, axes, positions, HELIUM_FACTOR, kernels, field,
                        deposit, geometry, UNIT_DENSITY, UNITS_TIME_S, KPC_CM, MSUN_G)
from rar_wallaby_mom0_geometry import axes as sky_axes, RAYS, ray_support
from ngc2403_external_halo import halo_parameters, dm_v2
import native

data = Path("/home/kjhan/BackUP/rar/data")
wa = data/"wallaby"
light = wa/"outer_s4g"
targets = {t["galaxy"]:t for t in read(Path("overview.csv")) if t["survey"]=="WALLABY" and int(t["stable"])}
wafiles = read(Path("wa_files.csv"))
survey = read(Path("screen.csv"))
prior = read(Path("prior.csv"))
old_phot = read(Path("stellar.csv"))
old_fields = read(Path("profiles.csv"))
angles = np.arange(8.,101.)
models = [("Q",0.,0.),("RAR",0.,0.)]+[("NFW",ds,dc) for ds,dc in product((-.15,0.,.15),(-.11,0.,.11))]
offsets = list(product((-.05,0,.05),(-5.,0.,5.)))
grids = [(256,128.),(384,192.),(512,128.)]
conversion = 1.e5**2/KPC_CM/100
G = MSUN_G/(KPC_CM*1.e10)/(UNIT_DENSITY*UNITS_TIME_S**2)
np.testing.assert_allclose([conversion,G],[native.SI,native.G],rtol=1.e-4,atol=0.)
native.check()
records, predictions, samples = [], [], []


def gravity(n,box,planes,r):
    dx = box/n
    index = np.abs(np.arange(n)-(n-1)/2)-.5
    rhs = np.zeros((n,n,n))
    for image,h in zip(planes,(.30,.20),strict=True):
        weights = .5*np.exp(-index*dx/h)*(-np.expm1(-dx/h))
        rhs += image[:,:,None]*weights
    np.testing.assert_allclose(rhs.sum(),sum(p.sum() for p in planes),rtol=1.e-10)
    rhs *= 4*np.pi*G/dx**3
    phi = native.poisson(rhs,dx)
    del rhs
    theta = np.arange(512)*2*np.pi/512
    axes3 = np.stack([np.cos(theta),np.sin(theta),np.zeros_like(theta)],axis=-1)
    coord = (r[:,None,None]*axes3).reshape(-1,3)
    def inward(pot):
        vec = native.field_at(pot,dx,coord).reshape(len(r),512,3)
        return -(vec*axes3).sum(axis=-1).mean(axis=1)*conversion
    bar = inward(phi)
    mat = kernels(n,box)
    expected = sum(field(plane,mat[:,:,i],1/dx,r)[0] for i,plane in enumerate(planes))
    np.testing.assert_allclose(bar,expected,atol=1.e-21,rtol=2.e-9)
    # Compute the additional potential from the divergence of the nonlinear field.
    phantom = native.phantom(phi,dx)
    phi += native.poisson(phantom,dx)
    return bar,inward(phi)


def common_rays(centres,frames,selected,support,wcs):
    pixels = np.array([selected[0]+np.array([-4.,0.,4.]),selected[1]+np.array([-4.,0.,4.])]).ravel()
    joint = np.ones(11,bool)
    for (q,pa),c,(dq,dp) in product(frames,centres,offsets):
        joint &= ray_support(support,wcs,c,min(q+dq,1.),(pa+dp)%180,pixels).all(axis=0)
    return joint & joint[::-1]


def response(xy,weights,rad,phase,proj,q,pa,header,ray_mask):
    # One common circular-speed fit to the noiseless first moments at both sides of each ring.
    uv = np.vstack([RAYS[ray_mask], -RAYS[ray_mask]])
    where = sky_axes(pa).T@(np.diag([1.,q])@uv.T)*rad
    diff = xy[:,None,:]-where[:,:,None]
    fwhm = np.array([header["BMAJ"],header["BMIN"]])*3600.
    rotated = np.einsum("ij,jkl->ikl",sky_axes(header["BPA"]),diff)
    power = ((rotated/fwhm[:,None,None])**2).sum(axis=0)
    kernel = np.exp(-4*np.log(2.)*power)*weights
    f = np.sqrt(1.-q*q)*uv[:,0]
    assert np.all(kernel.sum(axis=1)>0)
    w = (f@kernel)*proj / ((f*f)@kernel.sum(axis=1))
    outside = (phase<angles.min())|(phase>angles.max())
    return w,np.abs(w[outside]).sum()/np.abs(w).sum()


def geometries(intermediate=False):
    for p in read(light/"photometry.csv"):
        galaxy = p["object"]
        cached, = (t for t in old_phot if t["galaxy"]==galaxy)
        D = float(cached["D"])
        scale = D*1000*u.arcsec.to(u.rad)
        t = targets[galaxy]
        m, = (a for a in wafiles if a["name"]==t["id"])
        row, = (a for a in survey if a["name"]==m["name"])
        path = wa/"dr2_mom0"/m["file"]
        assert path.name.endswith("_mom0.fits") and hashlib.sha256(path.read_bytes()).hexdigest()==m["sha256"]
        image,hdr = fits.getdata(path,header=True)
        image = image.squeeze()
        assert image.ndim==2 and hdr["BUNIT"].lower().replace(" ","")=="jy/beam*hz"
        wcs = WCS(hdr).celestial
        hi = SkyCoord(float(row["ra"]),float(row["dec"]),unit="deg")
        stellar = SkyCoord(float(p["ra"]),float(p["dec"]),unit="deg")
        support,q0,pa0,share = geometry(image,wcs,hi)
        np.testing.assert_allclose([q0,pa0],[float(t["q"]),float(t["pa"])],atol=1.e-8)
        centre,sky,sm,audit = stars(light,p,D,restore_edges=True)
        major,minor = [float(hdr[k])*3600 for k in ("BMAJ","BMIN")]
        omega = np.pi*major*minor/(4*np.log(2))
        pix = abs(np.linalg.det(wcs.pixel_scale_matrix))*3600**2
        y,x = np.nonzero(support)
        # Nearby approximation at z=0, omitting the WALLABY flux correction.
        hm = HELIUM_FACTOR*2.12*image[y,x].astype(float)*pix/omega*(1000*scale)**2
        gas = wcs.pixel_to_world(x,y)
        np.testing.assert_allclose([hm.sum(),sm.sum()],[float(cached[k]) for k in ("gas","stars")],rtol=1.e-11)
        frames = [(q0,pa0),(1-float(p["ellip1_25p5"]),float(p["pa1_25p5"])%180)]
        pair_data = [t for t in prior if t["galaxy"]==galaxy and t["distance_pass"]==t["coverage"]=="1"]
        pair_data.sort(key=lambda t:(-int(t["rays"]),int(t["a"])-int(t["b"]),int(t["a"])))
        pairs = [(int(t["a"]),int(t["b"])) for t in pair_data]
        assert pairs[0]==((40,68) if galaxy=="NGC5105" else (44,76))
        masks = [common_rays([stellar,hi],frames,key,support,wcs) for key in pairs]
        np.testing.assert_array_equal([mask.sum() for mask in masks],[int(t["rays"]) for t in pair_data])
        if intermediate and galaxy=="NGC5105":
            assert pairs==[(40,68)]
            pairs += [(44,48),(52,56),(60,64)]
            masks += [common_rays([stellar,hi],frames,key,support,wcs) for key in pairs[1:]]
            assert all(np.array_equal(mask,masks[0]) for mask in masks)
        r = angles*scale
        sky_xy = positions(gas,centre,np.eye(2))
        for frame,(q,pa) in zip(("HI","stars"),frames):
            rot = axes(np.rad2deg(np.arccos(q)),pa)
            sx,hx = [positions(z,centre,rot) for z in (sky,gas)]
            phase = np.linalg.norm(hx,axis=0)
            proj = np.sqrt(1-q*q)*hx[0]/np.maximum(phase,1.e-12)
            window = [[response(sky_xy,hm,t,phase,proj,q,pa,hdr,mask) for t in key]
                      for key,mask in zip(pairs,masks)]
            yield galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,scale


if __name__ == "__main__":
    for galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,scale in geometries():
        for n,box in grids:
            planes = [deposit(xy*scale,mass,n,box) for xy,mass in [(sx,sm),(hx,hm)]]
            bar,Q = gravity(n,box,planes,r)
            assert np.all(bar>0) and np.all(Q>0)
            if n==384:
                ref = [t for t in old_fields if t["galaxy"]==galaxy and t["frame"]==frame and int(t["n"])==n]
                assert len(ref)==13
                np.testing.assert_allclose(bar[np.searchsorted(angles,[int(t["r"]) for t in ref])],
                          [float(t["star"])+float(t["gas"]) for t in ref],rtol=2.e-9,atol=1.e-21)
            empirical = bar/(-np.expm1(-np.sqrt(bar/1.2e-10)))
            fields = [Q,empirical]+[bar+dm_v2(r,*halo_parameters(sm.sum(),ds,dc))*conversion/r
                                   for _,ds,dc in models[2:]]
            speed = np.sqrt(np.array(fields)*r/conversion)
            # Linear central continuation and constant outer speed affect only weak beam tails.
            injected = np.stack([np.interp(phase,np.r_[0.,angles],np.r_[0.,v]) for v in speed])
            meta = dict(galaxy=galaxy,frame=frame,n=n,box=box,D=D)
            for j,a in enumerate(angles):
                samples.append(dict(**meta,arc=a,kpc=r[j],bar=bar[j],Q=Q[j],RAR=empirical[j],NFW=fields[6][j]))
            for k,((a,b),response_pair) in enumerate(zip(pairs,window)):
                ids = np.searchsorted(angles,[a,b])
                projected = injected@np.stack([w for w,_ in response_pair]).T
                lost = max(v for _,v in response_pair)
                for mode,vel in [("intrinsic",speed[:,ids]),("beam",projected)]:
                    assert np.all(vel>0)
                    beta = np.log(vel[:,1]/vel[:,0])/np.log(b/a)
                    change = (2*beta-1)*np.log10(b/a)
                    delta = vel[0,1]-vel[:,1]*vel[0,0]/vel[:,0]
                    np.testing.assert_allclose(change, np.log10((vel[:,1]/vel[:,0])**2*a/b),atol=1.e-13)
                    tag = dict(**meta,a=a,b=b,primary=int(k==0),mode=mode)
                    for j,(model,ds,dc) in enumerate(models):
                        predictions.append(dict(**tag,model=model,ds=ds,dc=dc,vi=vel[j,0],vo=vel[j,1],
                                                beta=beta[j],dex=change[j],normalized_Q_minus_model=delta[j]))
                    records.append(dict(**tag,bar=np.log10(bar[ids[1]]/bar[ids[0]]),Q=change[0],RAR=change[1],
                                        NFW=change[6],lo=change[2:].min(),hi=change[2:].max(),
                                        bracketed=int(delta[2:].min()<=0<=delta[2:].max()),tail=lost,
                                        dv=delta[6],dv_lo=delta[2:].min(),dv_hi=delta[2:].max(),dv_rar=delta[1]))
            print(galaxy,frame,n,box,flush=True)
    assert len(records)==48 and len(predictions)==528
    write("summary",records)
    write("predictions",predictions)
    write("fields",samples)
    print("WALL_SPEED_VERIFIED")
