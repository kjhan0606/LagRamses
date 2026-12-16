"""Independent pressure-jump solution and slab integrals for the planar inflow."""
import csv
from math import sqrt, log
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def shock(r, u, v, dt):
    gamma = 5. / 3.
    alpha = (gamma-1.)/(gamma+1.)
    p = (gamma-1.)*u
    def dv(x):
        return (x-1.)*sqrt(2.*p/((gamma+1.)*r*(x+alpha)))
    lo, hi = 1., 2.
    while dv(hi) < v:
        hi *= 2.
    for _ in range(80):
        mid = .5*(lo+hi)
        if dv(mid) < v:
            lo = mid
        else:
            hi = mid
    ratio = (mid+alpha)/(alpha*mid+1.)
    width = dt*v/(ratio-1.)
    S = 2.*width*ratio*log(mid/ratio**gamma)
    assert width < .125 and .25 <= .5-dt*(v+sqrt(gamma*p/r))
    return mid, ratio, width, S


def measure(d, e, w, r, u, n, bins):
    vol = np.bincount(bins, weights=w)
    np.testing.assert_allclose(vol, 2./n, rtol=0, atol=1.e-13)
    mass = np.bincount(bins, weights=w*d/r)
    ds = np.bincount(bins, weights=w*d/r*np.log((e/u)/(d/r)**(5./3.)))
    return mass/vol, np.cumsum(ds)


def inspect(record):
    n, box, beta = (int(record[key]) for key in ("n", "box", "beta"))
    with np.load(f"collision_{n}_{box}_b{beta}.npz") as data:
        first, last, clock = (data[k] for k in ("first", "last", "clock"))
    dt = clock[-1, 2]-clock[0, 2]
    m = 2**first[:, 0].astype(int)
    x = (first[:, 1].astype(int) % m + .5)/m
    distance = abs(x-.5)
    w = m.astype(float)**-3
    bins = np.floor(distance*n).astype(int)
    r, u = first[0, 2:4]
    v = abs(first[0, 4])/r
    np.testing.assert_allclose(first[:, 2]/r, 1., atol=0., rtol=1.e-12)
    np.testing.assert_allclose(first[:, 3]/u, 1., atol=0., rtol=1.e-12)
    p_ratio, contrast, a, exact = shock(r, u, v, dt)
    np.testing.assert_allclose([a, exact], [float(record[k]) for k in ("shock_x", "continuum_S")],
                               atol=0., rtol=1.e-12)
    frac = np.clip(.5+m*(a-distance), 0., 1.)
    dens = r*(1.+frac*(contrast-1.))
    mom = (1.-frac)*r*v
    energy0 = u+.5*r*v*v
    energy = frac*u*p_ratio+(1.-frac)*energy0
    filtered, ref = measure(dens, energy-.5*mom**2/dens, w, r, u, n, bins)
    d, e = last[:, :2].T
    full = e+.5*np.sum(last[:, 2:]**2, axis=1)/d
    rho, measured = measure(d, e, w, r, u, n, bins)
    j = n*3//16-1
    np.testing.assert_allclose([ref[j], measured[j]],
                               [float(record[k]) for k in ("projected_centre_S", "centre_S")],
                               atol=1.e-14, rtol=2.e-12)
    rows = []
    for i in range(n//8, n//4):
        b = i/n
        mask = distance < b
        mass = 2.*r*(b+v*dt)
        total = 2.*(b*energy0+v*dt*(energy0+2.*u/3.))
        np.testing.assert_allclose([w[mask]@dens[mask], w[mask]@energy[mask]],
                                   [mass, total], atol=0., rtol=5.e-13)
        rows.append(dict(n=n, box=box, beta=beta, half_width=b, front=a,
                         exact_S=exact, projected_ratio=ref[i-1]/exact,
                         measured_ratio=measured[i-1]/exact,
                         mass_error=(w[mask]@d[mask])/mass-1.,
                         energy_error=(w[mask]@full[mask])/total-1.))
    print(n, box, beta, "slab S/S*, projected, mass error, energy error")
    for row in rows:
        print("  "+" ".join(f"{row[k]:.7g}" for k in
              ("half_width", "measured_ratio", "projected_ratio", "mass_error", "energy_error")))
    return rows, (a, contrast, filtered, ref/exact, rho, measured/exact)


def plot(data):
    a, c, fil, ref, rho0, s0 = data[0]
    _, _, _, _, rho1, s1 = data[1]
    plt.rcParams.update({"font.family":"serif", "mathtext.fontset":"stix", "font.size":10,
                         "pdf.fonttype":42, "axes.linewidth":.8, "xtick.direction":"in",
                         "ytick.direction":"in", "xtick.top":True, "ytick.right":True})
    fig, (top, low) = plt.subplots(2, 1, figsize=(3.5, 3.8), sharex=True)
    fig.subplots_adjust(hspace=0, left=.17, right=.965, bottom=.135, top=.98)
    edges = np.arange(9)/32.
    top.plot([0., a, a, .25], [c, c, 1., 1.], color="0.15", lw=1., ls=":", label="Continuum")
    low.plot([0., a, .25], [0., 1., 1.], color="0.15", lw=1., ls=":")
    for d, s, color, name, pattern, sym in [
        (fil, ref, "#737373", "Cell average", "--", "s"),
        (rho0, s0, "#1266A0", r"$\beta=0$", "-", "o"),
        (rho1, s1, "#BC4817", r"$\beta=1$", "-.", "^")]:
        top.stairs(d[:8], edges, baseline=None, color=color, lw=1.45, ls=pattern, label=name)
        low.plot(edges, np.r_[0., s[:8]], color=color, lw=1.2, ls=pattern, marker=sym,
                 ms=3.6, markerfacecolor="white", mew=.95, clip_on=False)
    top.set_ylim(.55, max(4., .3+max(rho0.max(),rho1.max())))
    top.set_yticks([1.,2.,3.,4.])
    top.set_ylabel(r"$\langle\rho\rangle/\rho_i$")
    top.legend(loc="upper right", frameon=False, fontsize=10, borderaxespad=.2,
               handlelength=1.65, handletextpad=.5, labelspacing=.15)
    low.set_xlim(0, .25)
    low.set_xticks([0., .0625, .125, .1875, .25], ["0", "1/16", "1/8", "3/16", "1/4"])
    low.set_ylim(-.08, 1.46)
    low.set_yticks([0., .4, .8, 1.2])
    low.set_xlabel(r"Distance from the collision plane, $b$")
    low.set_ylabel(r"$S(b)/S_\ast$")
    low.axvline(.1875, color=".7", lw=.7, zorder=0)
    fig.savefig("gas_shock.pdf", metadata={"CreationDate":None, "ModDate":None})
    fig.savefig("gas_shock.png", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    rows, curves = [], {}
    with open("collision.csv") as h:
        for record in csv.DictReader(h):
            values, data = inspect(record)
            rows.extend(values)
            if record["n"] == "32" and record["box"] == "2":
                curves[int(record["beta"])] = data
    assert len(rows) == 24
    with open("slabs.csv", "x", newline="") as h:
        writer = csv.DictWriter(h, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    plot(curves)
    print("Pressure jump, cell averages and central slab integrals verified.")
