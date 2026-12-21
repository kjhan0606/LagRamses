"""Compare a marked parent with the eight child values in the actual paired inputs."""
from pathlib import Path
import json
import numpy as np
from lcdm_g434_trace_density import grid


def pooled(d):
    n,m,k = d.shape
    return d.reshape(n//2,2,m//2,2,k//2,2).mean((1,3,5),dtype=float)


def stats(x,y):
    diff = x-y
    rms = lambda a: float(np.sqrt(np.mean(a*a)))
    return dict(n=len(x),rms_parent=rms(x),rms_difference=rms(diff),
                relative_rms=rms(diff)/rms(x),max_abs=float(abs(diff).max()))


def pair(b,i):
    om = .315 if b=="l" else .0493017
    def field(level,name):
        return grid(Path(f"tier/{b}/ic{level}/ic_{name}"),99,level,box_mpc_h=100.,omega_m=om)
    parent,off = field(i,"refmap")
    child,c = field(i+1,"refmap")
    start = c-2*off
    stop = start+child.shape[::-1]
    assert (start%2==0).all() and (stop%2==0).all() and (start>=0).all()
    assert (stop<=2*np.array(parent.shape[::-1])).all()
    window = tuple(slice(a//2,z//2) for a,z in zip(start[::-1],stop[::-1]))
    use = parent[window]>0
    assert use.sum()==np.count_nonzero(parent)
    def values(level,key):
        f,o = field(level,key)
        np.testing.assert_array_equal(o,off if level==i else c)
        return f[window][use].astype(float) if level==i else f
    rho = values(i,"deltab")
    new = values(i+1,"deltab").astype(float)
    avg = pooled(new)[use]
    result = {"deltab":stats(rho,avg)}
    for key in (["velb","posc","velc"] if b=="l" else ["velb"]):
        for d in "xyz":
            x,y = values(i,key+d),values(i+1,key+d)
            result[key+d] = stats(x,pooled(y)[use])
            if key=="velb":
                result["mass_"+key+d] = stats(x,pooled((1+new)*y)[use]/(1+avg))
    return result


def main():
    report = {}
    for b,slot in (("l",13),("q",14)):
        om = .315 if b=="l" else .0493017
        for i in range(8,12):
            src = Path(f"tier/{b}/ic{i}")
            dst = Path(f"cut/{b}/ic{i}")
            files = {f.name for f in src.glob("ic_*")}
            assert len(files)==(15 if b=="l" else 10)
            assert files=={f.name for f in dst.glob("ic_*")}
            for f in files:
                shared = i<11 or f not in ("ic_refmap",f"ic_pvar_{slot:05d}")
                assert shared==(src/f).samefile(dst/f)
        assert (dst/"ic_refmap").samefile(dst/f"ic_pvar_{slot:05d}")
        mask,off = grid(dst/"ic_refmap",99,11,box_mpc_h=100.,omega_m=om)
        par,p = grid(dst.parent/"ic10/ic_refmap",99,10,box_mpc_h=100.,omega_m=om)
        assert np.isin(mask,[0,1]).all() and int(mask.sum(dtype=float))==6226176
        assert np.isin(pooled(mask),[0,1]).all() and (off%2==0).all()
        np.testing.assert_array_equal(np.argwhere(pooled(mask))+off[::-1]//2,np.argwhere(par)+p[::-1])
        rho,o = grid(dst/"ic_deltab",99,11,box_mpc_h=100.,omega_m=om)
        np.testing.assert_array_equal(o,off)
        mass = (6226176+rho[mask==1].sum(dtype=float))/8**11*(1 if b=="q" else .04930169880390167/.3149999976158142)
        report[b] = dict(expected_mask_mass=mass,levels={i:pair(b,i) for i in (11,12,13)})
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
