"""Test the azimuthally averaged radial force at fixed gas shell mass."""
from ddo52_dense_symmetry import (meta,source,angles,radii,primary,mass_map,transform,radial_fields,
                                  stellar,bend,halo_predictions)
import csv
import numpy as np

with open("dense.csv") as f:
    ref={(int(r["n"]),r["map"],int(r["order"])):r for r in csv.DictReader(f) if r["nphi"]=="4096"}
if len(ref)!=12:
    raise ValueError("Missing median control")
with open("mean.csv","x") as table,open("radial.csv","x") as profile:
    w=csv.writer(table,lineterminator="\n")
    p=csv.writer(profile,lineterminator="\n")
    w.writerow("n map order Q E Q_E delta_mean delta_median Q_NFW Q_DC14 max_rel_B max_rel_Q angular_change".split())
    p.writerow("n map order arcsec mean_B_si mean_Q_si rel_B rel_Q".split())
    for k in ("natural","robust"):
        path,ms,mg=mass_map(meta,k)
        maps={1:path,**{i:transform(path,k,i)[0] for i in (2,4)}}
        for n in (256,512):
            for order,file in maps.items():
                values=radial_fields(file,source,n,radii,ms,mg)
                if not np.isfinite(values).all():
                    raise ValueError("Nonfinite force")
                anchor=ref[n,k,order]
                np.testing.assert_allclose([bend(g) for g in np.median(values,axis=2)],
                    [float(anchor[x]) for x in ("baryon","Q")],rtol=0,atol=1e-12)
                b,q=values.mean(axis=2)
                if min(b)<=0 or min(q)<=0:
                    raise ValueError("Undefined positive force ratio")
                Q=bend(q)
                E=bend(b/(-np.expm1(-np.sqrt(b/1.2e-10))))
                _,hs,_=halo_predictions(radii,primary,stellar,b,k)
                nominal,=[h for h in hs if h["stellar_offset_dex"]==h["concentration_offset_dex"]==0]
                H=np.array([nominal[c] for c in ("primary_contrast_dex","dc14_primary_contrast_dex")])
                nested=np.array([bend(values[1,:,::stride].mean(axis=1)) for stride in (2,1)])
                if order==1:
                    b0,q0,h0,e0,nested0=b,q,H,E,nested
                db,dq=b/b0-1,q/q0-1
                np.testing.assert_allclose(db,0,atol=1e-10,rtol=0)
                np.testing.assert_allclose([*H,E],[*h0,e0],atol=1e-12,rtol=0)
                change=nested-nested0
                row=[n,k,order,Q,E,Q-E,change[1],anchor["delta_Q_E"],*(Q-H),
                     max(abs(db)),max(abs(dq)),change[1]-change[0]]
                w.writerow(row)
                print(*row,flush=True)
                for data in zip(angles,b,q,db,dq,strict=True):
                    p.writerow([n,k,order,*data])
