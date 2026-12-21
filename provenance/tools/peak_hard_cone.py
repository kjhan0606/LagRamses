"""Count integer zoom masks and bound the effect of split directional ties."""
import json
from pathlib import Path
import sys

import numpy as np
from lcdm_g434_trace_density import grid


def read(name):
    return json.loads(Path(name).read_text())


def geometry():
    origin, outer, sector = [read(name+"/origin.json") for name in ("r12","r24","mz")]
    assert origin["radius"]==12 and outer["radius"]==24 and sector["sector"]=="-z"
    assert origin["centre"]==outer["centre"]==sector["centre"]==[15,226,88]
    v = np.indices((49,)*3).reshape(3,-1)-24
    xyz = (v+np.array(origin["centre"])[:,None])%256
    def data(name):
        g,off=grid(Path(name),99,8,box_mpc_h=100.,omega_m=.0493017)
        assert g.shape==(256,)*3 and not off.any()
        return g[tuple(xyz[::-1])].astype(float)
    a,b,c = [data(d+"/ic8/ic_pvar_00013") for d in ("r12","r24","mz")]
    r2 = np.sum(v*v,axis=0)
    inside,whole = r2<=144,r2<=576
    np.testing.assert_array_equal(a,inside)
    np.testing.assert_array_equal(b,whole)
    assert inside.sum()==origin["count"] and whole.sum()==outer["count"]
    axes = abs(v)==abs(v).max(axis=0)
    weights = (~inside & axes[2] & (v[2]<0))/axes.sum(axis=0)
    np.testing.assert_array_equal(c,weights.astype(np.float32))
    w = inside+whole*c
    lower = inside | (whole & (c==1))
    upper = inside | (whole & (c>0))
    rho = (1.+data("r12/ic8/ic_deltab"))/256**3
    assert rho.min()>0 and np.all(lower<=w) and np.all(w<=upper)
    def shape(mask):
        count=int(mask.sum())
        return dict(parent_cells=count,initial_gas_mass=float(rho@mask),
                    unbuffered_sites={k:count*8**(k-8) for k in (11,12,13,14)})
    masks={k:shape(m) for k,m in (("inside",inside),("sphere24",whole),
                                   ("strict_cone_union",lower),("inclusive_cone_union",upper))}
    np.testing.assert_allclose([masks[k]["initial_gas_mass"] for k in ("inside","sphere24")],
                               [origin["predicted_mass"],outer["predicted_mass"]],rtol=1e-12,atol=0)
    credit=float(rho@(w-lower))
    deficit=float(rho@(upper-w))
    np.testing.assert_allclose(credit+deficit,rho@(upper.astype(float)-lower),rtol=1e-13,atol=0)
    site,=[s for s in read("r12/summary.json")["sites"] if s["rank"]==2]
    ratios={}
    for row in site["radii"]:
        gas=row["gas_mass"]
        ratios[str(row["radius_cells"])]=dict(aperture_mass=gas,
                maximum_extra_inclusive_fraction=deficit/gas,maximum_lost_strict_fraction=credit/gas)
    return dict(shapes=masks,tie_cells=int(np.sum(upper!=lower)),
                unassigned_tie_mass=deficit,assigned_tie_mass=credit,apertures=ratios)


def limits(geom,joint):
    out={}
    for r,row in joint.items():
        budget=geom["apertures"][r]
        out[r]={}
        for eps,entry in row["directional_bounds"].items():
            lo,hi=entry["lower"],entry["upper"]
            assert 0<=lo<=hi<=1+1e-12
            out[r][eps]=dict(inclusive_lower=lo,inclusive_upper=min(1.,hi+budget["maximum_extra_inclusive_fraction"]),
                             strict_lower=max(0.,lo-budget["maximum_lost_strict_fraction"]),strict_upper=hi)
    return out


if __name__=="__main__":
    mode,=sys.argv[1:]
    if mode=="geometry":
        result=geometry()
    elif mode=="limits":
        result=limits(read("geometry.json"),read("joint.json"))
    else:
        raise ValueError(mode)
    print(json.dumps(result,indent=2,allow_nan=False))
