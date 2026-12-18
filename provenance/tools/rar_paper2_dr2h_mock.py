"""Mock signed first moments for the candidate with six inward rings."""
from pathlib import Path
import json
import sys
import numpy as np
import rar_paper2_wallaby_mock_velocity as m

def setup(parent,chan,*,projection=None):
    base=Path("provenance/results")

    name="WALLABY J130235-113803"
    contract=json.loads((parent/"contract.json").read_text())
    index=contract["candidate_order"].index(name)
    def lookup(rel,variant=None):
        return [r for r in m.read(base/rel) if r["name"]==name and
                (variant is None or r["variant"]==variant)]
    source,=lookup("rar_p2_dr2h_select_1773332/candidates.csv")
    fit,=lookup("rar_p2_dr2h_profiles_1773173/geometry_fits.csv","r_outer")
    meta,=[r for r in lookup("wallaby_dr2h_paper2_frame/source_metadata.csv")
           if r["team_release"]==source["team_release"]]
    moment,=lookup("rar_p2_dr2h_optical_1769304/merged_manifest.csv")
    count,=lookup("rar_p2_dr2h_chancount_1773200/manifest.csv")
    assert source["hold"]=="0" and meta["id"]==moment["id"]==count["id"]
    assert moment["file"].endswith("_mom0.fits") and count["file"].endswith("_chan.fits")
    data=m.read_maps(source,{name:moment},{name:count},Path(moment["map_dir"]),chan)
    profile=lookup("rar_p2_dr2h_hi_1773203/hi_profiles.csv","nominal")
    field=m.spatial_setup(source,data,fit,profile)
    radii=(np.arange(6)+.5)*field["beam"]
    assert len(field["weights"])==6 and int(source["full_stellar_annuli"])==6
    rng=np.random.default_rng(20261220)
    order=rng.permutation(4096)[:3072]
    reference=np.arange(1024)
    truth=[np.arange(1024,3072)]*2
    arrays=np.load(parent/"draws.npz")
    models=("qumond","nfw")
    if projection is not None:
        alt,=lookup("rar_p2_dr2h_profiles_1773173/geometry_fits.csv",projection[0])
        alt_gas=lookup("rar_p2_dr2h_hi_1773203/hi_profiles.csv",projection[1])
        return m.spatial_setup(source,data,alt,alt_gas,fixed_weights=field["weights"])
    curves={(p,k):arrays[f"candidate{index}_{p}_{k}_kms"][order] for p in m.PRIORS for k in models}
    assert all(c.shape==(3072,6) and np.isfinite(c).all() and np.min(c)>0 for c in curves.values())
    window=max(np.quantile(c,.999) for c in curves.values())*np.sqrt(1-field["q"]**2)*1.35+5*max(m.SIGMAS)+25
    response=m.channel_response(m.C*m.CHANNEL_HZ/float(meta["freq"]),window)
    rms=float(meta["rms"])*float(meta["f_sum_corr"])/float(meta["f_sum"])
    cov={mode:m.noise_covariance(data,field,rms,response[0],mode) for mode in m.NOISE_MODELS}
    dispersion=rng.choice(m.SIGMAS,len(order))
    systemic=rng.normal(0.,5.,len(order))
    slope=rng.uniform(-.2,.2,len(order))
    return name,field,radii,curves,response,cov,dispersion,systemic,slope,order,reference,truth,rng,window


if __name__=="__main__":
    name,field,radii,curves,response,cov,dispersion,systemic,slope,order,reference,truth,rng,window=setup(*map(Path,sys.argv[1:]))
    archive=dict(order=order,dispersion=dispersion,systemic=systemic,outer_slope=slope,**cov)
    rec=dict(covariance=cov)
    summary=[]
    power=[]
    changes=[]
    for prior in m.PRIORS:
        rec[prior]={}
        for model in models:
            pred,lost,unsupported=m.predict(field,radii,curves[prior,model],response,dispersion,systemic,slope)
            assert np.isfinite(pred).all() and np.isfinite([lost,unsupported]).all()
            archive[prior+"_"+model]=rec[prior][model]=pred
            for j,r in enumerate(radii):
                lo,mid,hi=np.percentile(pred[:,j],[16,50,84])
                summary.append(dict(prior=prior,model=model,radius_arcsec=r,selected_pixels=field["pixels"][j],
                    dipole_p16=lo,dipole_median=mid,dipole_p84=hi,
                    noise_independent=np.sqrt(cov[m.NOISE_MODELS[0]][j,j]),
                    noise_hanning=np.sqrt(cov[m.NOISE_MODELS[1]][j,j]),
                    maximum_lost_flux=lost.max(),maximum_unsupported_flux=unsupported.max()))
        delta=rec[prior]["qumond"]-rec[prior]["nfw"]
        for j in (0,1):
            lo,mid,hi=np.percentile(delta[:,-1]-delta[:,j],[16,50,84])
            v=np.eye(6)[-1]-np.eye(6)[j]
            changes.append(dict(prior=prior,inner_beam=.5+j,outer_beam=5.5,
                rise_p16=lo,rise_median=mid,rise_p84=hi,
                reversal=np.mean((delta[:,j]<0)&(delta[:,-1]>0)),
                noise_independent=np.sqrt(v@cov[m.NOISE_MODELS[0]]@v),
                noise_hanning=np.sqrt(v@cov[m.NOISE_MODELS[1]]@v)))
        for mode in m.NOISE_MODELS:
            power.extend(m.mock_scores({name:rec},{name:"45146"},prior,mode,reference,truth,rng))
        print(prior,changes[-1],flush=True)
    assert len(power)==16 and all(r["q_selected"]+r["nfw_selected"]+r["inconclusive"]==1024 for r in power)
    m.write("mock_power.csv",power)
    m.write("contrast.csv",changes)
    m.write("dipoles.csv",summary)
    np.savez_compressed("mocks.npz",**archive)
    Path("contract.json").write_text(json.dumps(dict(name=name,seed=20261220,reference=1024,
        calibration=1024,evaluation=1024,window_kms=window,channel_hz=m.CHANNEL_HZ,
        limits="Fixed optical geometry and H I mask, assumed noise, isolated QUMOND, unstripped NFW. No measured velocities."),indent=2))
