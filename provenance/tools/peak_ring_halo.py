"""Test spherical mass feasibility and quantify a monotone-density approximation."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import linprog

t = np.genfromtxt("reference.tsv", names=True)
r = t["r"]
G = 4.30091727e-6
smooth = t["smooth_Q"]**2-t["smooth_N"]**2
ring = t["ring_Q"]**2-t["ring_N"]**2
fixed = np.sqrt(t["ring_N"]**2+smooth)
volume = 4*np.pi/3*np.diff(np.r_[0., r**3])
A = np.tril(np.ones((len(r), len(r))))*volume*G*1e8/r[:, None]
rows = {}
for label, v2 in (("smooth", smooth), ("ring", ring)):
    mass = r*v2/G
    density = np.diff(np.r_[0., mass])/volume
    np.testing.assert_allclose(A@(density/1e8), v2, rtol=1e-12)
    flags = np.diff(density)>0
    rows[label] = dict(min_shell_density=float(min(density)), rising_intervals=int(flags.sum()),
                       negative_shells=int((density<0).sum()))
    if label == "ring":
        # Nonnegative decreasing shell densities. Minimize max residual in V squared.
        D = np.diff(np.eye(len(r)), axis=0)
        lhs = np.vstack((np.c_[A, -np.ones(len(r))], np.c_[-A, -np.ones(len(r))],
                         np.c_[D, np.zeros(len(D))]))
        fit = linprog(np.r_[np.zeros(len(r)), 1.], A_ub=lhs,
                      b_ub=np.r_[v2, -v2, np.zeros(len(D))], bounds=(0, None), method="highs")
        assert fit.success and np.max(D@fit.x[:-1]) < 1e-8
        model2 = A@fit.x[:-1]
        np.testing.assert_allclose(max(abs(model2-v2)), fit.fun, atol=1e-6)
        fitted = np.sqrt(t["ring_N"]**2+model2)
        rows[label].update(minimax_v2_kms2=fit.fun, max_speed_error_kms=max(abs(fitted-t["ring_Q"])))
        np.savetxt("shells.tsv", np.c_[r, mass, density, fit.x[:-1]*1e8, fitted], delimiter="\t",
                   header="outer_kpc mass_msun density_msun_kpc3 fitted_density_msun_kpc3 fitted_speed_kms")
rows["max_fractional_mass_adjustment"] = max(abs(ring/smooth-1))
print(json.dumps(rows, indent=2, allow_nan=False))

plt.rcParams.update({"font.size": 11, "axes.labelsize": 11, "legend.fontsize": 11, "pdf.fonttype": 42})
fig, (a,b) = plt.subplots(2,1,figsize=(7.2,6.3), sharex=True, gridspec_kw={"hspace":0})
for ax in (a,b):
    ax.axhline(0, color=".72", lw=.8)
    ax.axvline(2.18, color=".65", ls=":", lw=1.)
    ax.tick_params(direction="in", right=True, top=True)
    ax.set_xlim(1.48,2.92)
a.plot(r, t["ring_Q"]-t["smooth_Q"], lw=2.3, color="#17447b", label="QUMOND")
a.plot(r, fixed-t["smooth_Q"], lw=1.9, ls="--", color="#b75216", label="Fixed halo")
a.set_ylabel("Speed change (km/s)")
a.set_ylim(-9, 7)
a.set_yticks([-8,-4,0,4])
a.legend(loc="upper left", frameon=False)
b.plot(r, t["ring_Q"]-fixed, color="#b75216", lw=2, label="Fixed halo")
b.plot(r, t["ring_Q"]-fitted, color="#00766d", lw=1.8, label="Refitted halo")
b.set_ylabel("QUMOND − model (km/s)")
b.set_xlabel("Radius (kpc)")
b.set_ylim(-1.5,1.4)
b.set_yticks([-1,-.5,0,.5,1])
b.legend(loc="upper left", frameon=False)
for suffix in ("pdf", "png"):
    fig.savefig("ring."+suffix, bbox_inches="tight", dpi=170)
