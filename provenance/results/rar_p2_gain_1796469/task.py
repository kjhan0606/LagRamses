"""Measure projected response to the H I integrated map at fixed gas dynamics."""
import sys

import numpy as np

sys.path.insert(0, ".")
from radial import setup, ins
from fixed import read, write


def main():
    from transfer import image
    responses,sites,archive = [],[],{}
    for row in read("selection"):
        if row["prior"]!="constant_sfr_broad":
            continue
        i,name,tag = int(row["index"]),row["name"],row["batch"]
        entry, = [u for u in read("rings") if u["name"]==name]
        strength = float(row["strength"])
        field,data,design,radial,view,rms,dv = setup(entry,strength)
        _,_,(src,_,gas,_) = image(entry)
        cat = "DR1_flux" if tag=="DR1" else "DR2H_meta"
        meta, = [u for u in read(cat) if u["name"]==name and u["team_release"]==src["team_release"]]
        flux_factor = float(meta["f_sum_corr"])/float(meta["f_sum"])
        obs = data["image"]*flux_factor
        model = field["convolve_emission"](np.ones_like(radial))
        W = field["weights"]
        mask = np.any(W!=0,axis=0)
        assert (data["valid"][mask]).all() and model[mask].min()>0
        ratio = np.zeros_like(model)
        ratio[mask] = np.maximum(obs[mask],0)/model[mask]
        geo, = [t for t in read(tag+"_geo") if t["name"]==name and t["variant"]=="r_outer"]
        alt = ins.spatial_setup(src,data,geo,gas[strength],fixed_weights=W*ratio)
        for k in ("radius","cosine","intensity","slope"):
            np.testing.assert_allclose(field[k],alt[k],atol=1.e-12)
        adj = alt["adjoint"]
        archive[f"adj{i}"] = adj
        archive[f"ref{i}"] = field["adjoint"]
        archive[f"radial{i}"] = radial
        archive[f"radius{i}"] = field["radius"]
        archive[f"intensity{i}"] = field["intensity"]
        archive[f"slope{i}"] = field["slope"]
        archive[f"view{i}"] = view
        archive[f"dv{i}"] = dv
        for probe in (np.ones_like(view),view,view*radial,np.sin(7*view+radial)):
            direct = field["convolve_emission"](probe)
            np.testing.assert_allclose((W*ratio*direct).sum(axis=(1,2)),adj@probe,atol=1.e-10)
        nominal = field["adjoint"]@view
        assert nominal.min()>0
        gains = (adj@view)/nominal
        monopole = adj.sum(axis=1)
        np.testing.assert_allclose((W*np.where(mask,np.maximum(obs,0),0)).sum(axis=(1,2)),
                                   monopole,atol=1.e-10)
        x = np.linspace(-1,1,len(gains))
        X = np.column_stack((np.ones_like(x),x))
        beta = np.linalg.lstsq(X,gains,rcond=None)[0]
        for ring,w in enumerate(W):
            pixels = w!=0
            responses.append(dict(index=i,name=name,ring=ring,pixels=pixels.sum(),
                             flux_ratio=(ratio*model)[pixels].sum()/model[pixels].sum(),
                             gain=gains[ring],fitted=X[ring]@beta,monopole=monopole[ring],
                             minimum_ratio=ratio[pixels].min(),maximum_ratio=ratio[pixels].max()))
        sites.append(dict(index=i,name=name,n=len(W),scale=flux_factor,pixels=mask.sum(),
                          negative=(obs[mask]<0).sum(),mean_gain=beta[0],gradient=beta[1],
                          max_residual=abs(gains-X@beta).max(),max_leak=abs(monopole).max(),
                          max_ratio=ratio[mask].max()))
        print(name,beta,flush=True)
    assert len(sites)==7 and len(responses)==25
    write("sites",sites)
    write("response",responses)
    np.savez_compressed("operator.npz",**archive)
    print("MAP_RESPONSE_VERIFIED")


if __name__=="__main__":
    main()
