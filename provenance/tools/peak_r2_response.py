"""Matched-gravity response of the wide gas zoom at fixed comoving positions."""
import json
from pathlib import Path

import numpy as np
from peak_r2_gas import (A_INITIAL, TARGET, addresses, centred, control, data,
                         initial, rms, snapshot)


def cosine(x,y):
    c = float(np.sum(x*y)/np.sqrt(np.sum(x*x)*np.sum(y*y)))
    assert abs(c)<=1+1.e-12
    return c


def split(q,n,l,ref=0.):
    g = q-n
    b = n-l-ref
    d = q-l-ref
    power = np.sum(d*d)
    assert power>0
    cross = 2*np.sum(g*b)/power
    projection = np.sum(g*d)/power
    norm = rms(d)
    np.testing.assert_allclose((rms(g)**2+rms(b)**2)/norm**2+cross,1.,atol=1.e-11,rtol=0)
    np.testing.assert_allclose((rms(g)/norm)**2+.5*cross,projection,atol=1.e-11,rtol=0)
    return dict(q=rms(q),n=rms(n),l=rms(l),q_minus_l=rms(q-l),q_minus_n=rms(g),
                n_minus_l_after_reference=rms(b),q_minus_l_after_reference=norm,
                gravity_over_total=rms(g)/rms(q-l),gravity_over_residual=rms(g)/norm,
                signed_projection=projection,cross_over_residual_power=cross,
                response_cosine=cosine(g,b),q_over_n=rms(q)/rms(n),q_n_cosine=cosine(q,n))


def diagnostic(v,g,seconds):
    kick = g*(seconds/1000.)
    return dict(rms_kms=rms(kick),cosine=cosine(v,kick),
                relative_error=rms(v-kick)/rms(v),fit=np.sum(v*kick)/np.sum(kick*kick))


def verify():
    control()
    x = centred(np.arange(48,dtype=float).reshape(3,-1))
    for sign in (-1,1):
        res = split(centred(4*x+7),centred(3*x+10),x, (2-2*sign)*x)
        np.testing.assert_allclose(res["signed_projection"],1/(1+2*sign))
        np.testing.assert_allclose(res["response_cosine"],sign)
        np.testing.assert_allclose(res["cross_over_residual_power"],4*sign/(1+2*sign)**2)
    fit = diagnostic(2*x,x*1.e-10,2.e13)
    np.testing.assert_allclose([fit["cosine"],fit["relative_error"],fit["fit"]],[1.,0.,1.],atol=1.e-12)


def remove_parent(x,ids):
    means = np.stack([np.bincount(ids,weights=r)/512 for r in x])
    y = x-means[:,ids]
    np.testing.assert_allclose(rms(means)**2+rms(y)**2,rms(x)**2,rtol=1.e-11,atol=0)
    return y


def measure(q,n,l,reference,seconds):
    stats = {}
    for f,s in (("density",slice(0,1)),("velocity_kms",slice(1,4)),("force_ms2",slice(4,7))):
        stats[f] = split(q[s],n[s],l[s],0. if f=="force_ms2" else reference[s])
    stats["endpoint_kick"] = diagnostic(q[1:4]-n[1:4],q[4:7]-n[4:7],seconds)
    return stats


def main():
    verify()
    index,offset,d2 = addresses()
    pos = np.column_stack(np.nonzero(index>=0))+offset
    parent = np.ravel_multi_index((pos//8).T,(256,)*3)
    q0,l0 = [initial(b,index,offset) for b in "ql"]
    reference = q0-l0
    reference[1:] *= A_INITIAL/TARGET
    del q0,l0
    previous = data(Path("previous.json"))
    meta = {}
    fields = {}
    for b in "qnl":
        values,meta[b] = snapshot(b,index,offset,len(d2))
        fields[b] = values[:7]
        if b!="n":
            for key in ("dx_kpc","seconds","gas_mass","leaves","a"):
                np.testing.assert_allclose(meta[b][key],previous[b][key],atol=0,rtol=1.e-12)
    for key in ("seconds","steps","dx_kpc","a","leaves"):
        np.testing.assert_allclose(meta["q"][key],meta["n"][key],atol=0,rtol=1.e-12)
    report = dict(metadata=meta,apertures={})
    for r in (2,4,12):
        keep = d2<=r*r
        _,ids,count = np.unique(parent[keep],return_counts=True,return_inverse=True)
        assert np.all(count==512)
        old = previous["apertures"][str(r)]
        assert int(keep.sum())==old["cells"]
        arrays = [centred(x[:,keep]) for x in (*fields.values(),reference)]
        full = measure(*arrays,meta["q"]["seconds"])
        for name,key in (("density","delta"),("velocity_kms","velocity_kms")):
            np.testing.assert_allclose([full[name]["q_minus_l"],full[name]["q_minus_l_after_reference"]],
                [old[key]["final"]["difference"],old[key]["rms_change"]],rtol=1.e-10,atol=0)
        np.testing.assert_allclose(full["force_ms2"]["q_minus_l"],old["acceleration_ms2"]["difference"],
                                   rtol=1.e-10,atol=0)
        sub = measure(*(remove_parent(x,ids) for x in arrays),meta["q"]["seconds"])
        report["apertures"][r] = dict(cells=int(keep.sum()),parents=len(count),full=full,within=sub)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
