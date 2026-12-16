"""Use the same LLF 128^3 denominator for every change of gravity response."""
import csv
import numpy as np
from scipy.fft import fftn

MODELS = ["limit128", "limit64", "llf", "hllc", "mc"]


def restrict(x):
    m = len(x)
    assert x.shape == (m,)*3 and m in (64,128)
    f = m//32
    a = x.reshape(32,f,32,f,32,f).transpose(0,2,4,1,3,5)
    return np.sum(a.astype(np.longdouble),axis=(3,4,5))/f**3


def compare(fine):
    if fine:
        MODELS.append("fine")
    D = {}
    clk = None
    for method in MODELS:
        arrays = []
        for gas in ("newtonian","qumond"):
            with np.load(f"{method}_{gas}.npz") as rec:
                if clk is None:
                    clk = rec["clock"]
                np.testing.assert_array_equal(rec["clock"],clk)
                init = rec["initial"]
                if not arrays:
                    start = init
                else:
                    np.testing.assert_array_equal(init,start)
                rho = restrict(rec["final"])
                arrays.append(rho/rho.mean()-1)
        D[method] = fftn(arrays[1]-arrays[0],norm="forward")
    np.testing.assert_array_equal(D["limit64"],D["llf"])
    norm = np.linalg.norm
    wave = np.arange(-16,16)
    k2 = np.fft.ifftshift(sum(x*x for x in np.ix_(wave, wave, wave)))
    original = list(csv.DictReader(open("growth.csv")))
    rows = []
    for lo,hi in ((0,7),(7,15),(7,10),(10,15)):
        mask = (k2>lo**2)&(k2<=hi**2)
        fields = {k:v[mask] for k,v in D.items()}
        ref = fields["limit128"]
        denom = norm(ref)
        changes = [("LLF_mesh","llf","limit128"), ("flux64","hllc","llf"),
                   ("slope64","mc","hllc"), ("method64","mc","llf")]
        if fine:
            fields["gap64"] = fields["mc"]-fields["llf"]
            fields["gap128"] = fields["fine"]-ref
            changes.extend([("method128","fine","limit128"),("MC_mesh","mc","fine"),
                            ("interaction","gap128","gap64")])
        for label,l,r in changes:
            u,v = fields[l],fields[r]
            if label=="interaction":
                np.testing.assert_allclose(u-v,(fields["fine"]-fields["mc"])-(ref-fields["llf"]),
                                           atol=1.e-23,rtol=1.e-13)
            diff = u-v
            # Split along the right-hand reference at each transition.
            parallel = np.real(np.vdot(v,diff))/norm(v)
            perp = norm(diff-parallel*v/norm(v))
            dist = norm(diff)
            np.testing.assert_allclose(parallel**2+perp**2,dist**2,rtol=1.e-13,atol=0.)
            band = f"{lo}_{hi}"
            if label in ("LLF_mesh","flux64","slope64","method64"):
                old, = [a for a in original if a["band"]==band and a["signal"]=="difference"
                        and a["test"]==("limit64" if label=="LLF_mesh" else l) and a["reference"]==r]
                np.testing.assert_allclose([dist,norm(v)], [float(old[k]) for k in ("absolute","baseline")],
                                           rtol=2e-10,atol=2e-16)
            rows.append(dict(band=band,change=label,n=int(mask.sum()),denominator=float(denom),
                             distance=float(dist/denom),parallel=float(parallel/denom),perp=float(perp/denom),
                             amplitude_change=float((norm(u)-norm(v))/denom)))
            print(band,label,*[f"{100*rows[-1][k]:.7f}" for k in ("distance","parallel","perp","amplitude_change")])
    name = "factorial.csv" if fine else "common.csv"
    with open(name,"x",newline="") as out:
        wr = csv.DictWriter(out,rows[0].keys(),lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


if __name__=="__main__":
    import sys
    if len(sys.argv)>1 and sys.argv[1:]!=["--fine"]:
        raise ValueError("Only --fine is supported")
    compare(len(sys.argv)>1)
