"""Paper III. Compare a Kuzmin disc and a retrospective two-grid example."""
import json
import math
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad


def speed_squared(r, a, rho):
    # Plotted excess comes only from the single archived halo per M/L.
    return sum(h*np.where(r < t, r*r*(1-.6*(r/t)**2), .4*t**3/r)
               for t, h in zip(a, rho))


def density(r):
    # Units G=M=a0=b=1. Return 4 pi G rho, averaging the positive
    # integral for the equivalent halo independently of the QUMOND boost.
    t = 1.+r*r
    def integrand(u):
        return (1.+1./t+(1.+4*u)/(1.+4*u*t))/math.sqrt(t*(1.+4*u*t))
    return quad(integrand, 0., 1., epsabs=1.e-13, epsrel=1.e-12)[0]


def main():
    fields = json.loads(Path("bounds.json").read_text())
    joint = json.loads(Path("common.json").read_text())
    assert len(fields) == 4 and len(joint) == 2
    mpl.rcParams.update({"font.family":"DejaVu Serif", "mathtext.fontset":"stix",
        "axes.linewidth":.65, "font.size":10, "xtick.labelsize":8.7, "ytick.labelsize":8.7,
        "axes.labelsize":11, "legend.fontsize":10, "pdf.fonttype":42,
        "xtick.direction":"in", "ytick.direction":"in"})
    fig = plt.figure(figsize=(6.96, 2.93))
    ax = fig.add_axes([.083, .156, .334, .821])
    b = fig.add_axes([.537, .5665, .448, .4105])
    c = fig.add_axes([.537, .156, .448, .4105], sharex=b, sharey=b)
    blue, rust, gray = "#005f81", "#b04b15", "#6c6a72"
    for z in (ax, b, c):
        z.tick_params(which="both", top=True, right=True, pad=2)
    w = np.linspace(.0, 1., 1501)
    x = w*(1.-w*w)
    y = x*.5 + w*np.sqrt((1.-w*w)*(1.+.25*(1.-w*w)))
    ax.plot(x, y, lw=1.45, color=blue, label="QUMOND")
    points = np.r_[np.linspace(.035, .95, 15), .973, .991, .998, 1/math.sqrt(7), 2/math.sqrt(7)]
    r = points/np.sqrt(1.-points**2)
    bar = r/(1.+r*r)**1.5
    q = bar*(.5+np.sqrt(.25+1.+r*r))
    m = [quad(lambda t:t*t*density(t), 0., R, epsabs=1.e-13, epsrel=1.e-11)[0] for R in r]
    total = bar + np.array(m)/r**2
    np.testing.assert_allclose(total, q, rtol=1.e-11)
    assert abs(bar[-1]-bar[-2]) < 1.e-14 and total[-1] > total[-2]
    print("Kuzmin integral", len(r), "max error", max(abs(total-q)), "matched", bar[-2:], q[-2:])
    np.savetxt("kuzmin.csv", np.c_[r,bar,q,total], delimiter=",", comments="",
               header="R_over_b,gbar_over_a0,gQ_over_a0,disc_plus_halo_over_a0")
    ax.plot(bar[:-2], total[:-2], "o", mfc="white", mec=rust, mew=.96, ms=4.3,
            label="Disc + halo")
    ax.plot(bar[-2:], total[-2:], "o--", lw=.9, ms=4.2, color="#24212a")
    ax.set(xlim=(-.006,.408), ylim=(-.014,1.), xlabel=r"$g_{\rm bar}/a_0$",
           ylabel=r"$g_{\rm tot}/a_0$")
    ax.set_xticks([0,.1,.2,.3,.4])
    ax.set_yticks([0,.2,.4,.6,.8])
    ax.text(.04,.96,"Kuzmin disc", transform=ax.transAxes, va="top")
    ax.legend(loc="lower right", frameon=False, borderaxespad=.2, handletextpad=.35,
              handlelength=1.45, labelspacing=.13)
    b.set(xlim=(.3,21.45), ylim=(-.161,.213))
    b.set_yticks([-.10,0,.10])
    b.set_xticks([2,5,8,11,14,17,20])
    b.tick_params(labelbottom=False)
    c.set_xlabel(r"$R\ \mathrm{(kpc)}$")
    fig.text(.448,.567,r"$(V_{\rm disc+halo}-V_{\rm Q})/\sigma_V$",
             va="center", ha="center", rotation=90, fontsize=11)
    lines = []
    for z, fit, ml in zip((b,c),joint,(.5,.7)):
        assert fit["ml"] == ml
        z.axhline(0., lw=.55, color=gray, zorder=0)
        z.text(.026,.926, r"$\Upsilon_\star="+format(ml,'.2f')+"$",
               transform=z.transAxes, va="top")
        for j,(pc,sym,color) in enumerate(((125,"o",blue),(62.5,"s",rust))):
            d, = (d for d in fields if d["ml"] == ml and d["cell_pc"] == pc)
            radius = np.array(d["radii"])
            h = speed_squared(radius, fit["fit"]["knots_kpc"], fit["fit"]["weights"])
            v = np.sqrt(d["b"]+h)
            np.testing.assert_allclose(v, fit["fit"]["speeds"][64*j:64*(j+1)], atol=1.e-10, rtol=0)
            delta = (v-d["q"])/d["sig"]
            assert len(radius)==64 and max(abs(delta)) <= fit["common"][1] < .116
            np.testing.assert_allclose(np.linalg.norm(delta), fit["distances"][j], rtol=1.e-11)
            lines.extend((ml, pc, R, V, Q, S, D) for R,V,Q,S,D in zip(radius,v,d["q"],d["sig"],delta))
            z.plot(radius, delta, sym, ms=3.1 if j==0 else 4., mfc=color if j==0 else "none",
                   mew=.6 if j==0 else .8, mec=color, label=f"{pc} pc")
    b.legend(loc="upper right", frameon=False, ncol=2, borderaxespad=.09,
             handletextpad=.21, handlelength=.75, columnspacing=.68)
    assert len(lines) == 256
    np.savetxt("paired_speeds.csv", lines, delimiter=",", comments="",
               header="ML,cell_pc,R_kpc,V_disc_halo_kms,VQ_kms,sigma_kms,residual_sigma")
    fig.savefig("halo_degeneracy.pdf",metadata={"CreationDate":None})
    fig.savefig("halo_degeneracy.png",dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
