"""One line of nodes across all rings in the split-companion experiment."""
import json
from pathlib import Path
import sys

import numpy as np
from peak_ddo154_trace import REF, acceleration, trace
from peak_ddo154_los import check, r

prior = json.loads(Path("trajectories.json").read_text())
check(prior["radii_kpc"], r, rtol=0, atol=0)


def matrices(velocity):
    # LOS divided by sin(i), columns for alpha=0 and pi/2.
    n = velocity.shape[1]
    phi = np.arange(n)*2*np.pi/n
    u, v = velocity[..., 0], velocity[..., 1]
    y = np.stack((u*np.sin(phi)+v*np.cos(phi), -u*np.cos(phi)+v*np.sin(phi)), axis=-1)
    # Subtract even orders and refit both m=1 terms on every ring.
    odd = (y - np.roll(y, n//2, axis=1))/2
    design = np.stack((np.cos(phi), np.sin(phi)), axis=1)
    residual = odd-design@(2/n*(design.T@odd))
    third = np.stack((np.cos(3*phi), np.sin(3*phi)), axis=1)
    amplitude = 2/n*(third.T@residual)
    g3 = amplitude.transpose(0, 2, 1)@amplitude/2
    total = residual.transpose(0, 2, 1)@residual/n
    assert np.linalg.eigvalsh(total-g3).min() > -1.e-15
    return g3, total


def summary(g3, total, sl):
    h = g3[sl].mean(axis=0)
    t = total[sl].mean(axis=0)
    base = np.linalg.cholesky(t)
    inv = np.linalg.inv(base)
    frac = np.linalg.eigvalsh(inv@h@inv.T)
    assert min(frac) >= -1.e-10 and max(frac) <= 1+1.e-10
    return dict(third_rms_kms=np.sqrt(np.linalg.eigvalsh(h)),
                odd_residual_rms_kms=np.sqrt(np.linalg.eigvalsh(t)),
                third_power_fraction=frac, third_matrix=h, odd_matrix=t)


def test():
    phi = np.arange(128)*2*np.pi/128
    # Construct planar velocities whose projected signals are 2 cos(3 phi)
    # and 3 sin(3 phi), with extra m=1 and m=2 nuisance terms.
    a, b = 2*np.cos(3*phi)+7*np.sin(phi), 3*np.sin(3*phi)+10*np.cos(2*phi)
    u = a*np.sin(phi)-b*np.cos(phi)
    v = a*np.cos(phi)+b*np.sin(phi)
    h, t = matrices(np.stack([u, v], axis=-1)[None])
    check(h[0], np.diag([2., 4.5]), atol=1.e-13)
    check(h, t, atol=1.e-13)
    # Minima cannot be chosen independently for orthogonal principal axes.
    h = np.array([np.diag([1., 4.]), np.diag([4., 1.])])
    z = summary(h, h+.5*np.eye(2), slice(None))
    check(z["third_rms_kms"], np.sqrt(2.5), rtol=1.e-13)
    check(z["third_power_fraction"], 5/6, rtol=1.e-13)


def measure(path, model, name, t):
    fields = []
    for key in ("disc_one", "disc_pair"):
        vel, diag = trace(acceleration(path, key, model), t, 64, 128, 1.)
        fields.append(vel)
    v = fields[1]-fields[0]
    g3, total = matrices(v)
    reference = prior["cases"][name][str(t)]["fine"]["third"]
    bounds = np.sqrt(2*np.linalg.eigvalsh(g3))
    check(bounds, np.array([reference[k] for k in ("minimum","maximum")]).T, atol=1.e-12, rtol=1.e-11)
    summary_all = summary(g3, total, slice(None))
    print(name, t, "all", summary_all["third_rms_kms"], "odd", summary_all["odd_residual_rms_kms"],
          "power", summary_all["third_power_fraction"], "interior", summary(g3, total, slice(1, -1))["third_rms_kms"])
    return dict(all_rings=summary_all, interior=summary(g3, total, slice(1, -1)),
                third_by_radius=g3, odd_by_radius=total)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size":10,"font.family":"serif","mathtext.fontset":"stix",
                         "xtick.direction":"in","ytick.direction":"in","pdf.fonttype":42})
    fig, ax = plt.subplots(1, 2, figsize=(6.9, 3.1), sharex=True, sharey=True, gridspec_kw={"wspace":0})
    fig.subplots_adjust(left=.119, right=.98, top=.97, bottom=.18)
    for panel, t in zip(ax, ("50", "100")):
        cold = prior["cases"]["qumond"][t]["fine"]["third"]
        linear = REF["times"][t]["third"]
        panel.tick_params(top=True, right=True)
        panel.set(xlim=(.84, 7.98), ylim=(-.008, .296), xticks=[1, 2, 3, 4, 5, 6, 7], xlabel=r"$R$ (kpc)")
        panel.text(.05, .94, t+" Myr", transform=panel.transAxes, va="top")
        panel.fill_between(r, cold["minimum"], cold["maximum"], color="#a2cfe0", alpha=.75,
                           label="Range over directions")
        panel.plot(r, linear["rms_orientation"], "--", color="#aa4d22", label="Linear, rms")
        panel.plot(r, cold["rms_orientation"], "-o", ms=3.5, lw=1.25, color="#075379", label="Orbits, rms")
    ax[0].set_ylabel(r"$A_3/\sin i$ (km s$^{-1}$)")
    ax[0].legend(loc="upper left", bbox_to_anchor=(0., .855), frameon=False, handlelength=1.5)
    fig.savefig("third.pdf", metadata={"CreationDate":None})
    fig.savefig("third.png", dpi=160)


if __name__ == "__main__":
    test()
    out = {name:{t:measure(Path(sys.argv[1]), j, name, t) for t in (50,100)}
           for j,name in enumerate(("newton","qumond"))}
    Path("common.json").write_text(json.dumps(dict(cases=out, radii_kpc=r, weights="equal azimuth and radius",
        units="km/s after division by sin(i), spatial RMS with one viewing direction across all rings"),
        default=lambda x:x.tolist(), indent=2, allow_nan=False)+"\n")
    plot()
