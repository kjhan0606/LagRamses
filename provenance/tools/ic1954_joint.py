"""Joint bounds on projected first and third velocity harmonics for IC 1954."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize
from ic1954_beam import design, opposing, weights, check, rms

LIMITS = (.25, .5, 1., 2., 3., 5., 7., 10.)


def components(v):
    return v.reshape(2, 2, 5).transpose(0, 2, 1).reshape(10, 2)


def pack(z):
    return z.reshape(2, 5, 2).transpose(0, 2, 1).ravel()


def amplitude(v):
    return np.linalg.norm(components(v), axis=1)


def solve(d, y):
    # Reorder columns to keep each cosine and sine pair together.
    order = components(np.arange(20)).ravel()
    a = d[:, order]
    check(pack(order), np.arange(20))
    x = np.zeros(20)
    free = np.linalg.lstsq(a, y, rcond=None)[0]
    records = []
    for limit in LIMITS:
        def loss(z):
            delta = a@z-y
            return .5*(delta@delta), a.T@delta
        def jac(z):
            return -2*np.repeat(np.eye(10), 2, axis=1)*z
        if max(amplitude(pack(free))) <= limit:
            x = free.copy()
        else:
            opt = minimize(loss, x, jac=True, method="SLSQP",
                           constraints=dict(type="ineq", fun=lambda z:limit**2-amplitude(pack(z))**2, jac=jac),
                           options=dict(maxiter=1500, ftol=1.e-14))
            x = opt.x/np.repeat(np.maximum(1., amplitude(pack(opt.x))/limit), 2)
        co = pack(x)
        assert max(amplitude(co)) <= limit+1.e-11
        v = y-d@co
        upper = rms(v)
        unit = v/max(np.linalg.norm(v), 1.e-15)
        lower = max(0., unit@y-limit*sum(amplitude(d.T@unit)))/np.sqrt(len(y))
        assert -1.e-10 <= upper-lower < 2.e-6, (lower, upper, limit)
        records.append(dict(limit=limit, rms=upper, lower=lower, coefficients=co))
    assert np.max(np.diff([r["rms"] for r in records])) < 2.e-6
    return records


def figure(cases):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size":10, "font.family":"serif", "mathtext.fontset":"stix",
                         "xtick.direction":"in", "ytick.direction":"in", "pdf.fonttype":42})
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.55), sharex=True, sharey=True,
                             gridspec_kw=dict(wspace=0))
    fig.subplots_adjust(left=.107, right=.985, top=.98, bottom=.205)
    for ax, t in zip(axes, (10, 25)):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(.21, 12.)
        ax.set_ylim(.007, 30.)
        ax.tick_params(top=True, right=True)
        ax.set_xticks([.25,.5,1,2,5,10], labels=["0.25","0.5","1","2","5","10"])
        ax.set_yticks([.01,.1,1,10], labels=["0.01","0.1","1","10"])
        ax.text(.94,.94, str(t)+" Myr", va="top", ha="right", transform=ax.transAxes)
        styles = (("hi_geometry","#086995","H I geometry"), ("infrared_geometry","#b24b1e","Infrared geometry"))
        for geometry, color, label in styles:
            rows = [np.array([m["rms"] for m in x["joint"]]) for x in cases
                    if x["label"][1:]==[geometry,512] and x["case"].endswith(f"_{t}")]
            assert len(rows)==4
            for i, row in enumerate(rows):
                ax.plot(LIMITS, row, color=color, alpha=.85, lw=1., marker="o", ms=2.5,
                        label=label if i==0 else None)
        ax.grid(axis="y", which="major", lw=.35, color=".85")
    axes[0].legend(loc="upper left", frameon=False, handlelength=1.3)
    axes[0].set_ylabel(r"Residual rms (km s$^{-1}$)")
    fig.text(.545,.052,r"Limit on each projected harmonic (km s$^{-1}$)", ha="center")
    fig.savefig("joint.pdf", metadata={"CreationDate":None})
    fig.savefig("joint.png", dpi=155)


def main(maps):
    ytest = np.r_[np.tile(np.r_[np.full(5, 3.), np.full(5, 4.)], 2), np.ones(25)]
    for z in solve(np.eye(45,20), ytest):
        check(z["rms"], np.sqrt((10*max(0., 5-z["limit"])**2+25)/45), atol=2.e-6)
    prior = json.loads(Path("bounded.json").read_text())["records"]
    records = []
    for block in json.loads(Path("velocity.json").read_text())["cases"]:
        origin, geometry, n = block["label"]
        with np.load(maps/f"{origin}_{geometry}.npz") as p:
            w, xy = weights(p["xy_arcsec"].T, p["intensity"], p["rotation"], p["beam"])
        d = opposing(w@design(xy))
        for key, item in block["cases"].items():
            free, = [row["fits"]["free"] for row in prior if
                     row["label"]==block["label"] and row["case"]==key]
            solution = solve(d, np.array(item["beam"]["values"]))
            for z in solution:
                assert z["rms"] >= free["rms"]-1.e-11
                if z["limit"] >= max(free["peak_third"], free["peak_first"]):
                    check(z["rms"], free["rms"], atol=1.e-11)
            records.append(dict(label=block["label"], case=key, joint=solution))
    for t in (10, 25):
        cases = [x for x in records if x["label"][2]==512 and x["case"].endswith(f"_{t}")]
        assert len(cases)==8
        for i, limit in enumerate(LIMITS):
            vals = [x["joint"][i]["rms"] for x in cases]
            print(t, limit, min(vals), max(vals))
    print("max_gap", max(z["rms"]-z["lower"] for x in records for z in x["joint"]))
    Path("joint.json").write_text(json.dumps(dict(records=records, units="km/s",
        scope="Projected velocity differences before convolution, separate first and third amplitude caps."),
        indent=2, allow_nan=False, default=lambda a:a.tolist())+"\n")
    figure(records)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
