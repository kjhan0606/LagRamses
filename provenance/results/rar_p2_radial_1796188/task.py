"""Radial shape separation for seven blind WALLABY targets at two force resolutions."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr

sys.path.insert(0,".")
import instrument as ins
from fixed import ARCSEC, KPC, PRIORS, nfw, read, write
from transfer import image


def setup(entry, strength):
    name, tag = entry["name"],entry["batch"]
    _, _, (src,_,gas,_) = image(entry)
    def one(table, **keys):
        row, = [r for r in read(tag+"_"+table) if r["name"]==name and all(r[k]==v for k,v in keys.items())]
        return row
    match = dict(team_release=src["team_release"])
    moment, count = one("mom",**match), one("chan",**match)
    if tag=="DR1":
        flux, quality = one("flux",**match), one("quality",**match)
        root = Path("DR1_images")
    else:
        assert tag=="DR2H" and src["hold"]=="0"
        flux = quality = one("meta",**match)
        root = Path(moment["map_dir"])
    assert moment["file"].endswith("_mom0.fits") and count["file"].endswith("_chan.fits")
    data = ins.read_maps(src,{name:moment},{name:count},root,Path(tag+"_counts"))
    field = ins.spatial_setup(src,data,one("geo",variant="r_outer"),gas[strength])
    radial = field["radius"]/field["beam"]
    view = field["cosine"]*np.sqrt(1-field["q"]**2)
    basis = np.column_stack((view,view*radial))
    design = field["adjoint"]@basis
    for j in range(2):
        sky = field["convolve_emission"](basis[:,j])
        np.testing.assert_allclose(design[:,j],(field["weights"]*sky).sum(axis=(1,2)),atol=1.e-10)
    assert np.linalg.matrix_rank(design)==2 and len(design)==int(entry["rings"])
    np.testing.assert_allclose(field["adjoint"].sum(axis=1),0.,atol=1.e-10)
    rms = float(quality["rms"])*float(flux["f_sum_corr"])/float(flux["f_sum"])
    dv = ins.C*ins.CHANNEL_HZ/float(flux["freq"])
    return field, data, design, radial, view, rms, dv


def main():
    forces = np.load("force.npz",allow_pickle=False)
    x = np.r_[0.,forces["radius"]]
    rows, checks, archive = [],[],{}
    selected = read("selection")
    assert len(selected)==14
    test = np.asarray(json.loads(Path("previous.json").read_text())["indices"])
    for i in range(7):
        info = [r for r in selected if int(r["index"])==i]
        assert [r["prior"] for r in info]==list(PRIORS)
        name,tag = info[0]["name"],info[0]["batch"]
        entry, = [r for r in read("rings") if r["name"]==name]
        print(name,flush=True)
        source = setup(entry,float(info[0]["strength"]))
        field,data,design,radial,view,rms,dv = source
        assert 0<radial.min() and radial.max()<=x[-1]
        contract = json.loads(Path(tag+"-contract.json").read_text())
        j = contract["candidate_order"].index(name)
        draws = np.load(tag+"-draws.npz",allow_pickle=False)
        rng = np.random.default_rng(20261220)
        sigma = rng.choice(ins.SIGMAS,4096)
        delta = rng.normal(0.,5.,4096)
        mass = field["intensity"]/field["intensity"].sum()
        n = len(design)
        archive[f"design{i}"] = design
        for prior in PRIORS:
            key = f"{i}_{prior}"
            prefix = f"candidate{j}_{prior}_"
            d,h,c = [draws[prefix+k] for k in ("distance_mpc","halo_mass_msun","concentration")]
            assert min(d)>0 and len(d)==4096
            np.testing.assert_allclose(d[:,None]*field["beam"]*(np.arange(n)+.5)*1.e3/ARCSEC,
                                       draws[prefix+"radius_kpc"],rtol=1.e-10)
            for mesh in ("base","fine"):
                b,q = [np.interp(radial,x,np.r_[0.,v])*KPC/1.e6 for v in forces[key+"_"+mesh]]
                predicted = np.zeros((2,len(d),n))
                bad = np.zeros((2,len(d)))
                limits = np.zeros((2,len(d)))
                # Keep the full spectral first moment. A six-sigma line
                # containment check below guards the nominal window.
                for start in range(0,len(d),32):
                    sl = slice(start,start+32)
                    r = d[sl,None]*field["radius"]*1.e3/ARCSEC
                    correction = sigma[sl,None]**2*field["slope"]
                    speeds = (r*q+correction,r*b+nfw(h[sl],c[sl],r)+correction)
                    for k,v2 in enumerate(speeds):
                        bad[k,sl] = (v2<0)@mass
                        los = np.sqrt(np.maximum(v2,0.))*view+delta[sl,None]
                        limits[k,sl] = abs(los).max(axis=1)+6*sigma[sl]+2*dv
                        predicted[k,sl] = los@field["adjoint"].T
                        if start==0:
                            direct = field["convolve_emission"](los[0])
                            np.testing.assert_allclose(predicted[k,0],(field["weights"]*direct).sum(axis=(1,2)),atol=1.e-10)
                assert np.isfinite(predicted).all()
                archive[key+"_"+mesh] = predicted
                archive[key+"_"+mesh+"_bad"] = bad
                archive[key+"_"+mesh+"_limit"] = limits
            # The same pairs enter both grids. Report zero-filled sensitivity
            # separately if any emission has negative squared speed.
            base, fine = [archive[key+"_"+m] for m in ("base","fine")]
            bad = np.maximum(archive[key+"_base_bad"],archive[key+"_fine_bad"])
            limits = np.maximum(archive[key+"_base_limit"],archive[key+"_fine_limit"])
            good = np.all(bad==0,axis=0)
            checks.append(dict(name=name,prior=prior,n=n,minimum_pixels=min(field["pixels"]),
                          max_invalid_Q=bad[0].max(),max_invalid_NFW=bad[1].max(),valid=int(good.sum()),
                          median_distance=np.median(d),max_needed=limits.max()))
            if name.startswith("WALLABY J124433") and prior==PRIORS[0]:
                weights = np.cross(*design.T)
                weights /= weights[1]
                med = np.median(abs((fine[0,test]-fine[1,test])@weights))
                ref, = [r for r in read("contrast") if r["halo"]=="NFW" and int(r["pressure"])]
                np.testing.assert_allclose(med,float(ref["median_abs"]),atol=1.e-10)
            for mode in ins.NOISE_MODELS:
                for window in (200.,300.):
                    velocity = ins.channel_response(dv,window)[0]
                    cov = ins.noise_covariance(data,field,rms,velocity,mode)
                    archive[f"{i}_{mode}_{int(window)}"] = cov
                    chol = np.linalg.cholesky(cov)
                    B = np.linalg.solve(chol,design)
                    basis, _ = np.linalg.qr(B)
                    def residual(y):
                        return y - basis@(basis.T@y)
                    def separate(pair):
                        white = np.linalg.solve(chol,(pair[0]-pair[1]).T)
                        local = residual(white)
                        np.testing.assert_allclose(local,white-B@np.linalg.lstsq(B,white,rcond=None)[0],atol=1.e-10)
                        return np.linalg.norm(white,axis=0),local
                    full, fine_res = separate(fine)
                    _, base_res = separate(base)
                    local = np.linalg.norm(fine_res,axis=0)
                    change = np.linalg.norm(fine_res-base_res,axis=0)
                    if name.startswith("WALLABY J124433") and prior==PRIORS[0] and window==200:
                        old, = [t for t in read("sampling") if t["covariance"]==mode and t["noise"]=="brightness"
                                and int(t["annuli"])==3 and t["halo"]=="NFW"]
                        np.testing.assert_allclose(ndtr(local[test]/2).mean(),float(old["accuracy"]),atol=1.e-10)
                    contained = limits.max(axis=0)<=velocity[-1]
                    for subset,mask in (("all",np.ones(len(good),bool)),("valid",good&contained)):
                        if not mask.any():
                            continue
                        rows.append(dict(name=name,prior=prior,noise=mode,window=window,subset=subset,
                                    trials=int(mask.sum()),contained=int(contained.sum()),
                                    full=np.median(full[mask]),shape=np.median(local[mask]),
                                    upper=np.percentile(local[mask],95),mesh_shift=np.median(change[mask]),
                                    mesh_larger=np.mean(change[mask]>=local[mask]),
                                    full_accuracy=ndtr(full[mask]/2).mean(),
                                    shape_accuracy=ndtr(local[mask]/2).mean()))
    write("rates",rows)
    write("controls",checks)
    np.savez_compressed("signals.npz",**archive)
    print("RADIAL_SEPARATION_VERIFIED")


if __name__=="__main__":
    main()
