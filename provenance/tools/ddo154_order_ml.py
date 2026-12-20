"""Vary stellar M/L at fixed gas, geometry and angular radii in DDO 154."""
from pathlib import Path
import json
import numpy as np
from ddo154_gas_structure import base, gas, source, stars, solve_disc, UNITS_TIME_S

rows, fields = [], []
for mesh in (512,1024):
    for height in base.heights:
        contract = dict(source, gas_exp_scaleheight_code=height/64)
        ref_mass = None
        for ml in (.5,.3,.7):
            print(mesh,height,ml,flush=True)
            masses,vb,vq = solve_disc(stars,gas,contract,ml,mesh//2,base.r,UNITS_TIME_S,4,dx=1/mesh)
            b,q = np.square([vb,vq])*base.scale
            assert min(b)>0 and min(q)>0
            if ml==.5:
                ref_mass = np.array(masses)
                np.testing.assert_allclose([b,q],base.A[height,(64,mesh)],rtol=2.e-9,atol=0)
            np.testing.assert_allclose(masses,ref_mass*[ml/.5,1],rtol=1.e-12,atol=0)
            va = np.sqrt((b/(-np.expm1(-np.sqrt(b/120))))/base.scale)
            args=dict(mesh=mesh,height=height,ml=ml)
            for k,theta in enumerate(base.angles):
                fields.append(dict(**args,arcsec=theta,b=b[k],q=q[k],vb=vb[k],vq=vq[k],vemp=va[k]))
            for i,j in base.pairs:
                factor=np.sqrt(base.r[j]/base.r[i])
                def delta(v):
                    return v[j]-factor*v[i]
                offset=np.log10(b[j]/b[i])
                row=dict(**args,inner=base.angles[i],outer=base.angles[j],offset_dex=offset,
                         selected=int(abs(offset)<=.05),dg=q[j]-q[i],dv=delta(vq),
                         empirical=delta(va),observed=delta(base.vc))
                assert np.sign(row["dv"])==np.sign(row["dg"])
                assert np.sign(row["empirical"])==np.sign(offset)
                rows.append(row)
assert len(rows)==24 and len(fields)==144
base.write_csv("pairs.csv",rows)
base.write_csv("fields.csv",fields)
sensitivity={}
for h in base.heights:
    for ml in (.3,.5,.7):
        lo,hi=[[x for x in rows if (x["mesh"],x["height"],x["ml"])==(m,h,ml)] for m in (512,1024)]
        assert len(lo)==len(hi)==2
        sensitivity[f"{h}_{ml}"]=dict(max_mesh_shift_kms=max(abs(x["dv"]-y["dv"]) for x,y in zip(lo,hi)),
            stable_selection=all(x["selected"]==y["selected"] for x,y in zip(lo,hi)),
            stable_sign=all(x["dv"]*y["dv"]>0 for x,y in zip(lo,hi)))
Path("summary.json").write_text(json.dumps(sensitivity,indent=2,allow_nan=False)+"\n")
print("DDO154_ORDER_ML_VERIFIED")
