"""Swap the L8 density and velocity fields at fixed sites in both zooms."""
from pathlib import Path
import json
import numpy as np
from qumond_peak_zoom_registration import cube, FIELDS

sites = {"q_PP": [244,168,81], "l_PP": [210,232,191]}
roots = {"q_PP": Path("zoom"), "l_PP": Path("control")}
shifts = {"parent": np.zeros(3,dtype=int)}
reference = {}
for site, root in roots.items():
    meta = json.loads((root/"summary.json").read_text())
    assert meta["site"] == site and meta["original_xyz"] == sites[site]
    shifts[site] = np.array(meta["shift_xyz"])
    np.testing.assert_array_equal(((shifts[site]+sites[site])%256+.5)/256,meta["shifted_box"])
    table = "reference.json" if site=="q_PP" else "control.json"
    for row in json.loads(Path(table).read_text()):
        reference[site,row["model"],row["level"]] = row["j_kpc_kms"]

offsets = np.indices((5,)*3).reshape(3,-1).T - 2
offsets = offsets[(offsets**2).sum(axis=1)<=4]
assert len(offsets)==33

def samples(model):
    data = {site:{} for site in sites}
    header = None
    for variant,root in {"parent":Path("zoom/parent"),**roots}.items():
        f = []
        for field in FIELDS:
            a,h = cube(root/model/"ics/level_008"/field)
            if header is None:
                header=h
            assert h==header and a.shape==(256,)*3
            f.append(a.T)
        for site,centre in sites.items():
            index = ((centre + shifts[variant] + offsets)%256).T
            gas = np.column_stack([a[tuple(index)] for a in f]).astype(float)
            assert np.isfinite(gas).all() and gas[:,0].min()>-1
            data[site][variant] = (1+gas[:,0],gas[:,1:])
    return offsets*(h[3]*h[7]*1000),data

def analyse(x,gas,site,model):
    def j(w,v):
        x0 = np.average(x,axis=0,weights=w)
        v0 = np.average(v,axis=0,weights=w)
        return np.average(np.cross(x-x0,v-v0),axis=0,weights=w)
    norm=np.linalg.norm
    wa,va=gas["parent"]
    a=j(wa,va)
    np.testing.assert_allclose(a,reference[site,model,"parent"],atol=1e-13,rtol=1e-8)
    result={}
    for name in sites:
        wb,vb=gas[name]
        b=j(wb,vb)
        if name==site:
            np.testing.assert_allclose(b,reference[site,model,8],atol=1e-13,rtol=1e-8)
        # Average both orders of exchanging density and velocity. Project the
        # vector change on (a+b)/(|a|+|b|) to obtain exactly |b|-|a|.
        dv=.5*((j(wa,vb)-a)+(b-j(wb,va)))
        dw=.5*((j(wb,va)-a)+(b-j(wa,vb)))
        np.testing.assert_allclose(dv+dw,b-a,atol=1e-14)
        proj=(a+b)/(norm(a)+norm(b))
        uniform=j(np.ones(33),vb-va)
        np.testing.assert_allclose(proj@(dv+dw),norm(b)-norm(a),atol=1e-14)
        np.testing.assert_allclose(j(wa,va+(vb-va).mean(0)),a,atol=1e-12)
        result["centred" if name==site else "distant"]=dict(
            parent=a.tolist(),zoom=b.tolist(),parent_norm=norm(a),zoom_norm=norm(b),
            delta_percent=100*(norm(b)/norm(a)-1),
            density_pp=100*proj@dw/norm(a),velocity_pp=100*proj@dv/norm(a),
            uniform_velocity_pp=100*proj@uniform/norm(a),
            velocity_swap_norm=norm(j(wa,vb)),density_swap_norm=norm(j(wb,va)),
            delta_v_rms_kms=norm(vb-va)/np.sqrt(33),
            delta_internal_v_rms_kms=norm((vb-va)-(vb-va).mean(0))/np.sqrt(33))
    return result

out={}
for m in "ql":
    x,g=samples(m)
    out[m]={s:analyse(x,g[s],s,m) for s in sites}
print(json.dumps(out,indent=2,allow_nan=False))
