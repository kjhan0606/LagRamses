"""Forecast shape information at a fixed footprint and several synthetic beams."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.signal import fftconvolve
from scipy.special import ndtr

sys.path.insert(0,".")
import forecast as fc
from shape import write
from forecast import ins


def resample(src, data, field, fit, n):
    # Use the original sky and source grids, including the original outer
    # taper. Change only the beam area, convolution, and annular sampling.
    factor = 3./n
    scaled = dict(data,beam_major=data["beam_major"]*factor,
                  beam_minor=data["beam_minor"]*factor,beam_area=data["beam_area"]*factor**2)
    theta, cosine, q = ins.geometry(data["east"],data["north"],fit)
    psf, _ = ins.kernel(scaled)
    _, pad = ins.kernel(data)
    ny,nx = data["image"].shape
    sub = ins.OVERSAMPLE
    yy,xx = np.indices(((ny+2*pad)*sub,(nx+2*pad)*sub))
    e,t = ins.offsets(data["wcs"],(xx+.5)/sub-pad-.5,(yy+.5)/sub-pad-.5,float(src["ra"]),float(src["dec"]))
    sr,sc,_ = ins.geometry(e,t,fit)
    # The original support has positive intensity. Recover it by an exact
    # radius lookup, preserving pixel order even for symmetric images.
    mask = np.isin(sr,field["radius"])
    np.testing.assert_array_equal(sr[mask],field["radius"])
    np.testing.assert_array_equal(sc[mask],field["cosine"])
    I = np.zeros_like(sr)
    I[mask] = field["intensity"]*factor**2
    def convolve(x):
        u = fftconvolve(x,psf,mode="same")[pad*sub:(ny+pad)*sub,pad*sub:(nx+pad)*sub]
        return u.reshape(ny,sub,nx,sub).mean(axis=(1,3))
    brightness = convolve(I)
    obs = []
    for j in range(n):
        use = data["valid"] & (theta>=j*scaled["beam_major"]) & (theta<(j+1)*scaled["beam_major"])
        assert use.sum()>=4, (n,j,use.sum())
        u = cosine - np.average(cosine[use],weights=brightness[use])
        obs.append(np.where(use,u/np.sum(brightness[use]*u[use]**2),0.))
    adj = []
    for a in obs:
        expanded = np.pad(np.repeat(np.repeat(a,sub,axis=0),sub,axis=1)/sub**2,pad*sub)
        adj.append((fftconvolve(expanded,psf,mode="same")*I)[mask])
    obs, adj = np.asarray(obs),np.asarray(adj)
    np.testing.assert_allclose(adj.sum(axis=1),0.,atol=1.e-10)
    np.testing.assert_allclose(adj@field["cosine"],(obs*convolve(I*sc)).sum(axis=(1,2)),atol=1.e-10)
    if n==3:
        np.testing.assert_allclose(adj,field["adjoint"],atol=1.e-12)
    return scaled,obs,adj


def main():
    src,stars,gas,field,response,orig,report = fc.setup()
    prior = fc.PRIORS[0]
    data = ins.read_maps(src,{fc.NAME:fc.beam.one("DR1_mom")},{fc.NAME:fc.beam.one("DR1_chan")},
                         Path("DR1_images"),Path("DR1_counts"))
    fit = fc.beam.one("DR1_geo",variant="r_outer")
    donors = fc.halo_inputs()
    draws = np.load("draws.npz",allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    tag = f"candidate{order.index(fc.NAME)}_{prior}_"
    test = np.asarray(json.loads(Path("previous.json").read_text())["indices"])
    assert len(np.unique(test))==len(test)==754
    rng = np.random.default_rng(fc.SEED)
    sigma = rng.choice(ins.SIGMAS,4096)[test]
    delta = rng.normal(0.,5.,4096)[test]
    prof = [p for p in fc.read("profile") if p["prior"]==prior and p["mesh"]=="fine"]
    x,b,q = np.array([[float(p[k]) for k in ("r_beam","gbar","gQ")] for p in prof]).T
    radial = field["radius"]/field["beam"]
    def accel(y):
        return np.interp(radial,np.r_[0.,x],np.r_[0.,y])*fc.KPC/1e6
    view = field["cosine"]*np.sqrt(1-field["q"]**2)
    basis = np.column_stack((view,view*radial))
    refs = {}
    with open("contrast.csv") as f:
        for row in csv.DictReader(f):
            if row["pressure"]=="1":
                refs[row["halo"]]=float(row["median_abs"])
    w = np.asarray(json.loads(Path("design.json").read_text())["weights"])
    dm = donors["m11q"][1]
    rows = []
    for n in (3,4,6):
        sky, weights, adj = resample(src,data,field,fit,n)
        design = adj@basis
        signals = {k:[] for k in ("Q","NFW","m11q")}
        for i in range(0,len(test),32):
            sl = slice(i,i+32)
            idx = test[sl]
            r = draws[tag+"distance_mpc"][idx,None]*field["radius"]*1e3/fc.ARCSEC
            v2 = r*accel(b)
            assert r.min()>0 and r.max()<dm["radius"][-1] and dm["dm_mass"][0]==0
            speed = dict(Q=r*accel(q),
                         NFW=v2+fc.nfw(draws[tag+"halo_mass_msun"][idx],draws[tag+"concentration"][idx],r),
                         m11q=v2+fc.G*np.interp(r,dm["radius"],dm["dm_mass"])/r)
            for k,a in speed.items():
                v = np.sqrt(np.maximum(0.,a+sigma[sl,None]**2*field["slope"]))
                # Full spectral moment. No change to the source velocity profile.
                signals[k].append((v*view+delta[sl,None])@adj.T)
        for alt in ("NFW","m11q"):
            diff = np.concatenate(signals["Q"])-np.concatenate(signals[alt])
            if n==3:
                np.testing.assert_allclose(np.median(abs(diff@w)),refs[alt],atol=1.e-10)
            for mode in ins.NOISE_MODELS:
                cov = ins.noise_covariance(sky,dict(weights=weights),report["rms_corrected"],response[0],mode)
                if n==3:
                    np.testing.assert_allclose(cov,orig[mode],atol=1.e-9)
                L = np.linalg.cholesky(cov)
                white = np.linalg.solve(L,diff.T)
                Q,_ = np.linalg.qr(np.linalg.solve(L,design))
                residual = white-Q@(Q.T@white)
                amp = np.linalg.norm(residual,axis=0)
                if n==3:
                    np.testing.assert_allclose(amp,abs(diff@w)/np.sqrt(w@cov@w),atol=1.e-11)
                assert np.all(amp<=np.linalg.norm(white,axis=0)+1.e-11)
                for scenario,scale in (("Jy_per_beam",1.),("brightness",(3./n)**2)):
                    rows.append(dict(halo=alt,annuli=n,beam=sky["beam_major"],
                                pixels_per_beam=sky["beam_minor"]/np.sqrt(sky["pixel_area"]),
                                covariance=mode,noise=scenario,rms_factor=scale,
                                full_median=np.median(np.linalg.norm(white,axis=0))/scale,
                                local_median=np.median(amp)/scale,local_p95=np.percentile(amp,95)/scale,
                                accuracy=np.mean(ndtr(amp/(2*scale)))))
    write("sampling.csv",rows)
    print("SYNTHETIC_BEAMS_VERIFIED",len(rows))


if __name__=="__main__":
    main()
