"""Measure the effect of volume restriction on the cutoff-15 response.

All Fourier norms count both signs once. The filter applied to the
simulation uses its own base cell averages. It cannot recover waves
above the base Nyquist frequency.
"""
from pathlib import Path
import csv
import sys
import numpy as np
from paired_forecast import low_modes
from paired_harmonics import average, modes, norm, shells, write

BANDS=[(0,7),(7,10),(10,15),(7,15),(15,23),(23,31),(15,31)]


def measured(root,n,clock):
    for branch in ("newtonian","qumond"):
        with np.load(root/branch/"density.npz") as f:
            np.testing.assert_array_equal(clock,f["clock"])
            if branch=="newtonian":
                I=f["initial"]
                N=f["final"]
            else:
                np.testing.assert_array_equal(I,f["initial"])
                Q=f["final"]
    for a in (I,N,Q):
        assert a.shape==(n,n,n) and np.min(a)>0 and np.max(a)<1.1 and np.isfinite(a).all()
        np.testing.assert_allclose(a.mean(),1.,atol=5.e-12,rtol=0.)
    return I,N,Q


def vector(x,n):
    """Independent cell sums and direct transform of the normalized difference."""
    I,N,Q=x
    r=len(I)//n
    nu=N/N.mean()
    qu=Q/Q.mean()
    diff=qu-nu
    def to_n(a):
        return sum(a[i::r,j::r,k::r] for i,j,k in np.ndindex(r,r,r))/r**3
    b=np.fft.fftn(to_n(diff),norm="forward")
    np.testing.assert_allclose(b,modes(average(Q,n))-modes(average(N,n)),atol=2e-15,rtol=0.)
    con=np.fft.fftn(diff,norm="forward")
    # Compare two implementations of translating the window, one via the
    # sinc ratio, one via the finite sum of subcell centre phase factors.
    clean=low_modes(con,n,source_average=True)
    sph=shells(n)
    use=(sph>0)&(sph<=(n//2-1)**2)
    j=np.rint(n*np.fft.fftfreq(n)).astype(int)
    ks=np.stack([j[idx] for idx in np.where(use)])
    gain=np.prod(np.exp(2j*np.pi/len(I)*ks[...,None]*np.arange(r)).mean(-1),axis=0)
    np.testing.assert_allclose(clean[use],con[tuple(ks)]*gain,rtol=1.e-12,atol=1.e-20)
    if n==len(I):
        np.testing.assert_allclose(b[use],clean[use],rtol=1.e-12,atol=1.e-19)
    return dict(D=b[use],U=clean[use],Q=modes(to_n(Q))[use],N=modes(to_n(N))[use],
                I=modes(to_n(I))[use])


def calc(window,lo,hi,mask,m,h,pr):
    a,b=m["D"][mask],h["D"][mask]
    c,d=m["U"][mask],h["U"][mask]
    p,pf=pr["clean256"][mask],pr["fold256"][mask]
    al=b-d
    ia=h["I"][mask]
    q,n=h["Q"][mask],h["N"][mask]
    def rel(v,ref):
        return norm(v-ref)/norm(ref)
    def cos(v,ref):
        return float(np.vdot(v,ref).real/(norm(v)*norm(ref)))
    projection=float(np.vdot(p,d).real/(norm(p)**2))
    assert abs(norm(d-projection*p)**2+(projection*norm(p))**2-norm(d)**2)<1e-22
    return dict(window=window,lo=lo,hi=hi,count=int(mask.sum()),
                initial=norm(ia),newton_growth=norm(n-ia),qumond_growth=norm(q-ia),
                D64=norm(a),D128=norm(b),U64=norm(c),U128=norm(d),prediction=norm(p),folded=norm(pf),
                mesh=rel(a,b),mesh_filtered=rel(c,d),mesh_U_D=norm(c-d)/norm(b),
                alias64=rel(a,c),alias128=rel(b,d),alias_forecast=rel(pf,p),
                mesh_alias_only=norm((a-c)-al)/norm(b),alias_cosine=cos(al,pf-p),
                forecast_change=rel(pr["clean128"][mask],p),
                folded_change=rel(pr["fold128"][mask],pf),
                prediction_D=rel(p,b),prediction_filtered=rel(p,d),prediction_folded=rel(pf,b),
                cosine_D=cos(p,b),cosine_filtered=cos(p,d),cosine_folded=cos(pf,b),
                projection=projection,orthogonal=norm(d-projection*p)/norm(d),
                initial_ratio=norm(ia)/norm(b),growth_ratio=norm(n-ia)/norm(b))


def main(medium,fine):
    if not __debug__:
        raise ValueError("Checks required")
    with np.load("forecast.npz") as f:
        arrays=dict(f)
    clock=arrays["clock"]
    assert clock.shape==(69,4) and np.all(np.diff(clock,axis=0)>0)
    print("Final z",1./clock[-1,1]-1)
    series={n:measured(root,n,clock) for n,root in ((64,medium),(128,fine))}
    with np.load("extended_64.npz") as f:
        np.testing.assert_array_equal(f["initial"],series[64][0])
        np.testing.assert_array_equal(f["clock"],clock)
    with open("bands.csv") as f:
        reference={r["band"]:r for r in csv.DictReader(f) if r["quantity"]=="D"}
    assert set(reference)=={"0_7","7_10","10_15","7_15"}
    agg,scale=[],[]
    for w in (32,64):
        sph=shells(w)
        radii=sph[(sph>0)&(sph<=(w//2-1)**2)]
        m,h=(vector(series[n],w) for n in (64,128))
        pr={k:arrays[f"{k}_{w}"] for k in ("clean128","clean256","fold128","fold256")}
        for lo,hi in BANDS+[(i-1,i) for i in range(1,w//2)]:
            if hi>=w//2:
                continue
            use=(radii>lo*lo)&(radii<=hi*hi)
            row=calc(w,lo,hi,use,m,h,pr)
            assert np.isfinite(list(row.values())).all()
            if hi-lo==1:
                scale.append(row)
                continue
            if w==32:
                ref=reference[f"{lo}_{hi}"]
                assert int(ref["count"])==row["count"]
                for tag,key in (("fine","D128"),("coarse","D64"),("relative","mesh")):
                    np.testing.assert_allclose(row[key],float(ref["mesh64_128_"+tag]),rtol=4e-8,atol=5e-16)
            print(w,lo,hi,*[f"{row[k]:.8g}" for k in ("D128","mesh","mesh_filtered","alias128","prediction_D","prediction_filtered","prediction_folded","cosine_filtered")])
            agg.append(row)
    assert len(agg)==11 and len(scale)==46
    for row in agg:
        group=[r for r in scale if r["window"]==row["window"] and row["lo"]<r["hi"]<=row["hi"]]
        assert sum(g["count"] for g in group)==row["count"]
        for k in ("D64","D128","U64","U128","prediction","folded"):
            np.testing.assert_allclose(np.sqrt(sum(g[k]**2 for g in group)),row[k],rtol=3e-14,atol=0)
    write("response.csv",agg)
    write("shells.csv",scale)
    print("Checks passed for all 11 bands, 46 unit shells and the three-mesh reference.")


if __name__=="__main__":
    main(*map(Path,sys.argv[1:3]))
