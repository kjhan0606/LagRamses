"""Compare the effects of fitting the stellar mass and a constant acceleration offset."""
import csv
import numpy as np
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, ".")
from projection import panels, rms, write


def read(name):
    return np.genfromtxt(name, delimiter=",", names=True, dtype=None, encoding="utf8")


def analyze():
    summary, common, radial = [], [], []
    for j, host in enumerate(("m12i", "m12f", "m12m")):
        t = read(f"profiles{j}.csv")
        with open(f"matches{j}.csv") as f:
            roots = list(csv.DictReader(f))
        assert len(roots) == 6 and (t["host"] == host).all()
        for n in (256, 384, 512):
            a = t[t["n"] == n]
            cuts = 30 if n == 384 else 20
            assert (a["cut"] == cuts).all()
            info = dict(host=host, n=n, cut=cuts)
            grid = a[a["trial"] == "scan"]
            np.testing.assert_array_equal(np.unique(grid["factor"]), np.arange(8, 16)/10)
            base = grid[grid["factor"] == 1]
            r = base["r"]
            np.testing.assert_array_equal(r, np.arange(3.25, 14, .5))
            masks = panels(r)
            fit = masks["fit"]
            for f in np.unique(grid["factor"]):
                z = grid[grid["factor"] == f]
                np.testing.assert_array_equal(z["r"], r)
                np.testing.assert_allclose(z["native"], base["original"] + (f-1)*base["star"], rtol=1.e-9)
                for region, sel in masks.items():
                    def mean_dex(col):
                        return np.log10(z[col][sel]/z["Q"][sel]).mean()
                    common.append(dict(**info, factor=f, region=region, fixed=mean_dex("original"),
                                       shared=mean_dex("native"), motion=mean_dex("rot")))
            for kind, key in (("gravity", "original"), ("motion", "rot")):
                match, = [m for m in roots if int(m["n"]) == n and m["target"] == kind]
                assert match["host"] == host
                if match["status"] == "outside":
                    print(host, kind, n, "outside trial range")
                    continue
                assert match["status"] == "matched"
                z = a[a["trial"] == kind]
                np.testing.assert_array_equal(z["r"], r)
                f = float(match["factor"])
                assert (z["factor"] == f).all()
                initial = np.log10(base[key]/base["Q"])
                scaled = initial - initial[fit].mean()
                res = np.log10(z[key]/z["Q"])
                both = np.log10(z["native"]/z["Q"])
                assert abs(res[fit].mean()) < 1.e-4
                # The field solver logs prediction minus target. Here the target is in the numerator.
                np.testing.assert_allclose(res[fit].mean(), -float(match["error_dex"]), atol=5.e-14, rtol=0.)
                for region, sel in masks.items():
                    summary.append(dict(**info, target=kind, factor=f, region=region,
                                        mean_start=initial[sel].mean(), mean_scaled=scaled[sel].mean(),
                                        mean_mass=res[sel].mean(), mean_shared=both[sel].mean(),
                                        rms_start=rms(initial[sel]), rms_scaled=rms(scaled[sel]),
                                        rms_mass=rms(res[sel]), gas_rms=rms(np.log10(z["rot"][sel]/z["original"][sel]))))
                for i, radius in enumerate(r):
                    radial.append(dict(**info, target=kind, factor=f, r=radius,
                                       start=initial[i], scaled=scaled[i], mass=res[i], shared=both[i]))
    assert len(common) == 216
    write("common", common)
    if summary:
        write("summary", summary)
        write("radial", radial)
    print("Matched", len(summary)//3, "of 18")


def plot():
    t = read("common.csv")
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.7), sharey=True, gridspec_kw={"wspace": 0})
    tracks = [("fixed", "#2268a0", "Original field"), ("motion", "#b25416", "Gas motion"),
              ("shared", "#28845c", "Both masses varied")]
    lims = []
    for j, host in enumerate(("m12i", "m12f", "m12m")):
        ax = axes[j]
        z = t[(t["host"] == host) & (t["region"] == "fit")]
        ax.axhline(0, color="0.35", lw=.8)
        ax.axvline(1, color="0.65", lw=.8, ls=":")
        for key, color, name in tracks:
            y = np.array([z[key][z["n"] == n] for n in (512, 256, 384)])
            x = z["factor"][z["n"] == 512]
            ax.fill_between(x, y.min(axis=0), y.max(axis=0), color=color, alpha=.18, lw=0)
            ax.plot(x, y[0], color=color, lw=1.5, marker="o", ms=3, label=name)
            lims.extend([y.min(), y.max()])
        ax.text(.05, .94, host, transform=ax.transAxes, va="top", fontsize=10)
        ax.set_xlim(.75, 1.55)
        ax.set_xticks([.8, 1, 1.2, 1.4])
        ax.tick_params(direction="in", top=True, right=True, left=True)
        ax.set_xlabel(r"$M_\star/M_{\star,0}$")
    span = max(lims) - min(lims)
    axes[0].set_ylim(min(lims)-.08*span, max(lims)+.5*span)
    axes[0].set_ylabel(r"$\langle\log_{10}(g_{\rm target}/g_{\rm Q})\rangle$")
    axes[-1].legend(loc="upper right", frameon=False, fontsize=10, handlelength=1.3)
    fig.subplots_adjust(bottom=.18, left=.09, right=.99, top=.98)
    fig.savefig("stellar.pdf")
    fig.savefig("stellar.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    analyze()
    plot()
    print("MW_MASS_COMPARISON_VERIFIED")
