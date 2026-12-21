"""Compare the two zooms at identical L11 addresses, counting only leaf volumes."""
import json
from pathlib import Path
import numpy as np
from lcdm_g434_trace_density import grid
from peak_r2_gas import addresses, initial, centred, rms, A_INITIAL, TARGET, data


def fields(b,i,xyz):
    def load(key):
        return grid(Path("tier",b,f"ic{i}","ic_"+key),99,i,box_mpc_h=100.,
                    omega_m=.315 if b=="l" else .0493017)
    f,o = load("refmap")
    sub = xyz-o
    assert (sub>=0).all() and (sub<np.array(f.shape[::-1])).all()
    addr = tuple(sub.T[::-1])
    flag = f[addr]
    result = []
    for col in ("deltab","velbx","velby","velbz"):
        field,p = load(col)
        np.testing.assert_array_equal(p,o)
        result.append(field[addr])
    return np.asarray(result,dtype=float),flag.astype(bool)


def collapse(b,xyz):
    x,flag = fields(b,11,xyz)
    root = np.arange(x.shape[1])
    raw = x.copy()
    total = np.zeros((8,len(root)))
    expected = data(Path("tier/summary.json"))["levels"]
    corners = np.indices((2,)*3).reshape(3,-1).T
    for i in range(11,15):
        leaves = ~flag if i<14 else flag
        if i==14:
            assert flag.all()
        assert int(leaves.sum())==expected[str(i)]["wide"]["cells"]
        selected = root[leaves]
        w = 8.**(11-i)
        def add(j,y):
            total[j] += w*np.bincount(selected,weights=y,minlength=len(raw[0]))
        add(0,np.ones(len(selected)))
        add(1,x[0,leaves])
        for j in (1,2,3):
            add(j+1,x[j,leaves])
            add(j+4,x[j,leaves]*(1+x[0,leaves]))
        if i<14:
            root = np.repeat(root[flag],8)
            xyz = (xyz[flag,None,:]*2+corners).reshape(-1,3)
            x,flag = fields(b,i+1,xyz)
    assert (total[0]==1).all() and np.isfinite(total).all() and (total[1]>-1).all()
    return raw,total[1:5],total[5:]/(1+total[1])


def report(x,y):
    u,v = centred(x),centred(y)
    d = rms(v-u)
    return dict(rms_wide=rms(u),rms_nested=rms(v),rms_difference=d,
                relative_difference=d/rms(u),mean_offset=(y-x).mean(1).tolist(),
                cosine=float(np.sum(u*v)/np.sqrt(np.sum(u*u)*np.sum(v*v))))


def main():
    index,offset,r2 = addresses()
    xyz = np.column_stack(np.nonzero(index>=0))+offset
    meta = data(Path("tier/summary.json"))["regions"]
    np.testing.assert_array_equal(data(Path("tier/coverage.json"))["shift"],
                                  data(Path("fields/coverage.json"))["shift_xyz"])
    old = data(Path("response.json"))
    assert abs(old["metadata"]["q"]["a"]-TARGET)<1e-14
    result = {r:dict(cells=int((r2<=r*r).sum())) for r in (1,2,4,12)}
    assert result[1]["cells"]==7*512
    change = {}
    for b in "ql":
        ref = initial(b,index,offset)
        raw,y,v = collapse(b,xyz)
        change[b] = y-ref
        for r,row in result.items():
            use = r2<=r*r
            if r in (1,12):
                np.testing.assert_allclose(1+y[0,use].mean(),meta["central" if r==1 else "wide"][b],
                                           rtol=1.e-12,atol=0)
            a,c,d = (arr[:,use] for arr in (ref,raw,y))
            row[b] = dict(density=report(a[:1],d[:1]),velocity_kms=report(a[1:],d[1:]),
                          mass_weighted_velocity_kms=report(a[1:],v[:,use]),
                          rms_density_restriction=rms(c[:1]-d[:1]),
                          rms_velocity_restriction_kms=rms(c[1:]-d[1:]))
    for r,row in result.items():
        use = r2<=r*r
        for label,sl,factor in (("velocity_kms",slice(1,4),A_INITIAL/TARGET),("density",slice(0,1),1.)):
            s = factor*rms(centred(change["q"][sl,use]-change["l"][sl,use]))
            cmp = dict(reference_shift=s)
            if r>1:
                benchmark = old["apertures"][str(r)]["full"][label]
                cmp.update(over_gravity=s/benchmark["q_minus_n"],
                           over_residual=s/benchmark["q_minus_l_after_reference"])
            row[label] = cmp
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
