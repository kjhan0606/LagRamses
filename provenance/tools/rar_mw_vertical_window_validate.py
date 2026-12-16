"""Resolve the narrow surviving blind Gaia forecast under added baryonic uncertainty."""

from functools import partial
from itertools import product
import json
from pathlib import Path

import numpy as np

from rar_isoquad import Sphere, test_axis, write
from rar_mw_vertical import POWER_THRESHOLD, baryon_models
from rar_mw_vertical_window_search import alternate_baryons, quadrature

PAIRS = {
    "outer_best_paired": ((11.,.5),(9.,1.5)),
    "local_nearly_sphere": ((9.,1.5),(8.,2.5)),
}
HEIGHTS = {"uniform":None,"thin":.3,"thick":.9}
GRIDS = {"fine":(512,768,1024,(-8,6)), "higher":(768,1152,1536,(-8,6)),
         "higher_extended":(768,1152,1536,(-10,8))}


def main():
    registered=json.loads(Path("window_search.json").read_text())
    local,=[r for r in registered["results"]["fine"] if r["footprint"]=="local_sphere" and
            r["family"]=="incl_local_baryons" and r["subtraction"]=="independent" and r["q_floor"]==1.]
    if tuple(map(tuple,(local["p"],local["q"])))!=PAIRS["local_nearly_sphere"]:
        raise ValueError("Unexpected registered local pair")
    if local["positive_pairs"]!=1:
        raise ValueError("The candidate selection changed")
    windows=sorted(set(w for pair in PAIRS.values() for w in pair))
    sources={name:model.source for name,model in baryon_models().items()}
    sources["local_mckee_plus_bulge"]=alternate_baryons
    for name, factor in (("gas_factor",.9),("gas_factor",1.1),("stellar_factor",.93),("stellar_factor",1.07)):
        sources[f"local_{name}_{factor}"]=partial(alternate_baryons,**{name:factor})
    rr,zz,base=quadrature(windows,24)
    weights={}
    for name,h in HEIGHTS.items():
        if h is None:
            weight=base
        else:
            weight=base*np.exp(-rr/2.35-zz/h)
        weights[name]=weight/weight.sum(axis=1,keepdims=True)
    force_rows, result_rows=[], []
    for grid,(ell,nmu,perlog,span) in GRIDS.items():
        sphere=Sphere(ell,nmu,perlog,span)
        test_axis(sphere,np.array(windows)[:,0],np.array(windows)[:,1])
        fields={}
        for name,source in sources.items():
            newton=sphere.newton(source)
            excess=sphere.excess(newton)
            sampled=np.array([sphere.force(f,rr.ravel(),zz.ravel())[1].reshape(rr.shape)/zz for f in (newton,excess)])
            fields[name]={key:(sampled*weight).sum(axis=2) for key,weight in weights.items()}
            for key,values in fields[name].items():
                for (r,z),bp,yp in zip(windows,*values,strict=True):
                    force_rows.append(dict(grid=grid,model=name,weight=key,radius_kpc=r,height_kpc=z,baryon=bp,excess=yp))
            print(grid,name,flush=True)
        for label,(p,q) in PAIRS.items():
            i,j=windows.index(p),windows.index(q)
            for wp,wq in product(weights,repeat=2):
                vp=np.array([f[wp][:,i] for f in fields.values()])
                vq=np.array([f[wq][:,j] for f in fields.values()])
                bar=vp[:,0]-vq[:,0]
                tp,tq=vp.sum(axis=1),vq.sum(axis=1)
                for family,n in (("registered_14",14),("expanded_18",len(fields))):
                    ds=tp[:n]-tq[:n]
                    for mode in ("paired","independent"):
                        gap=vp[:n,1]-vq[:n,1] if mode=="paired" else ds-max(bar[:n])
                        normal=np.hypot(tp[:n],tq[:n])*POWER_THRESHOLD
                        k=int(np.argmin(gap/normal))
                        result_rows.append(dict(grid=grid,case=label,weight_p=wp,weight_q=wq,family=family,
                                                subtraction=mode,min_contrast=float(np.min(gap)),
                                                max_contrast=float(np.max(gap)),
                                                min_fraction=float(np.min(gap/normal)),
                                                limiting_total_model=list(fields)[k],
                                                max_baryon_contrast_model=list(fields)[int(np.argmax(bar[:n]))]))
    write("force_validation",force_rows)
    write("contrast_validation",result_rows)


if __name__=="__main__":
    main()
