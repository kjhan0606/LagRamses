"""Separate amplitude and phase changes in the gas gravity response.

Use the difference of two independently normalized density contrasts.
The squared phase term is 4 |u| |v| sin²(Delta phi/2), defined to be
zero for a vanishing amplitude. No mode phase is unwrapped or fitted.
"""
import csv
from math import fsum, sqrt
from pathlib import Path
import sys
import numpy as np

TAGS = ("llf","hllc","mc","limit128","fine")
TESTS = [("LLF_mesh","llf","limit128"),("flux64","hllc","llf"),("slope64","mc","hllc"),
         ("method64","mc","llf"),("method128","fine","limit128"),("MC_mesh","mc","fine"),
         ("interaction","gap128","gap64")]


def export(source):
    """Use native 128-cubed arrays for both methods before coarsening.

    Sum deviations from unity in extended precision. Compare to the
    independent compact calculation grouping the LLF cells in two stages.
    """
    if np.finfo(np.longdouble).eps >= np.finfo(float).eps:
        raise ValueError("This export requires extended accumulation")
    common, initial, clock = {}, {}, None
    for tag in TAGS:
        for gas in ("newtonian","qumond"):
            key = tag+"_"+gas
            path = (source[0]/gas/"density.npz" if tag=="limit128" else source[1]/(key+".npz"))
            with np.load(path) as f:
                t = f["clock"]
                if clock is None:
                    clock = t
                np.testing.assert_array_equal(clock,t)
                assert t.shape==(69,4)
                size = 128 if tag in ("limit128","fine") else 64
                if size not in initial:
                    initial[size] = f["initial"]
                np.testing.assert_array_equal(initial[size],f["initial"])
                rho = f["final"]
            assert rho.shape==(size,)*3 and rho.min()>0. and np.all(np.isfinite(rho))
            if tag=="limit128":
                with np.load(source[1]/(key+".npz")) as old:
                    for field,name in ((initial[size],"initial"), (rho,"final")):
                        np.testing.assert_array_equal(field.reshape(64,2,64,2,64,2).mean(axis=(1,3,5)),old[name])
            m = size//32
            block = (rho.astype(np.longdouble)-1.).reshape(32,m,32,m,32,m)
            value = block.mean(axis=(1,3,5))
            avg = value.mean()
            assert abs(avg)<2.e-12
            common[key] = np.array((value-avg)/(1.+avg),dtype="<f8")
    with Path("fields.npz").open("xb") as f:
        np.savez_compressed(f,clock=clock,**common)
    print("Exported",len(common),"fields, final redshift",1/clock[-1,1]-1)


def split(x,y,w):
    a,b = abs(x),abs(y)
    amp = fsum(w*(a-b)**2)
    delta = np.angle(x)-np.angle(y)
    phase = fsum(4*w*a*b*np.sin(delta/2)**2)
    dist = fsum(w*abs(x-y)**2)
    np.testing.assert_allclose(amp+phase,dist,rtol=3.e-13,atol=0.)
    return dist,amp,phase


def report():
    if not __debug__:
        raise RuntimeError("Do not disable checks")
    # Test a pure rescaling, a phase rotation, a phase wrap and a zero coefficient.
    ones = np.ones(3)
    a = np.array([1,1j,1.+1j])
    test = split(a,2*a,ones)
    np.testing.assert_allclose(test,[4,4,0],atol=1.e-14)
    np.testing.assert_allclose(split(a,1j*a,ones),[8,0,8],atol=1.e-14)
    np.testing.assert_allclose(split(a,0*a,ones),[4,4,0],atol=1.e-14)
    assert split(np.array([-1+.01j]),np.array([-1-.01j]),np.ones(1))[2]<.000401
    d = {}
    with np.load("fields.npz") as inp:
        for tag in TAGS:
            f = inp[tag+"_qumond"]-inp[tag+"_newtonian"]
            assert f.shape==(32,)*3 and np.isfinite(f).all() and abs(f.mean())<1.e-18
            d[tag] = np.fft.rfftn(f,norm="forward")
    weight = np.ones((32,32,17))
    weight[:,:,1:-1] = 2.
    k = np.rint(np.fft.fftfreq(32)*32).astype(int)
    k2 = k[:,None,None]**2+k[None,:,None]**2+np.arange(17)**2
    d["gap64"] = d["mc"]-d["llf"]
    d["gap128"] = d["fine"]-d["limit128"]
    with Path("factorial.csv").open() as f:
        original = {(r["band"],r["change"]):r for r in csv.DictReader(f)}
    assert len(original)==28
    rows,checks = [],[]
    for lo,hi in ((0,7),(7,15),(7,10),(10,15)):
        band = f"{lo}_{hi}"
        mask = (k2>lo*lo)&(k2<=hi*hi)
        w = weight[mask]
        norm = lambda x:sqrt(fsum(w*abs(x)**2))
        scale = norm(d["limit128"][mask])
        for key,left,right in TESTS:
            x,y = d[left][mask], d[right][mask]
            dist,amp,phase = split(x,y,w)
            orig = original[band,key]
            assert int(orig["n"])==int(w.sum())
            diff = x-y
            gain = fsum(w*(np.conj(y)*diff).real)/norm(y)
            stats = dict(distance=sqrt(dist)/scale,amplitude_change=(norm(x)-norm(y))/scale,
                         parallel=gain/scale,perp=norm(diff-gain*y/norm(y))/scale)
            for key2,value in stats.items():
                checks.append(abs(value-float(orig[key2])))
            rows.append(dict(band=band,change=key,modes=int(w.sum()),**stats,
                             amplitude_distance=sqrt(amp)/scale,phase_distance=sqrt(phase)/scale,
                             phase_fraction=phase/dist))
            if (lo,hi)==(7,15):
                print(key,"vector %, net norm %, phase share of squared distance %",
                      *[round(100*rows[-1][k],8) for k in ("distance","amplitude_change","phase_fraction")])
    print("Number of cross-checks and maximum difference",len(checks),max(checks))
    assert max(checks)<1.e-8
    with Path("phase.csv").open("x") as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        assert sys.argv[1]=="export" and len(sys.argv)==4
        export(list(map(Path,sys.argv[2:])))
    else:
        report()
