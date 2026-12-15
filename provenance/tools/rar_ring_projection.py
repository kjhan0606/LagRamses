"""Reproduce Paper I from rings.json. Requires only Python 3, NumPy and Matplotlib."""
from pathlib import Path
from math import erf, sqrt
import json
import numpy as np

G = 4.30091727003628e-6   # kpc (km/s)^2 per solar mass
H = 0.0704                # km/s/kpc
KPC = 3.0856775814913673e19  # m
N = 128


def nfw(r, b, q, mass, offset):
    r200 = (mass*G/(100*H**2))**(1/3)
    z = mass*.704/1.e12
    tail = (z/2.e6)**.4
    c = 6.60*z**(-.110)*(1+tail)*10**offset
    x = r*c/r200

    def f(t):
        return np.log1p(t)-t/(1+t)
    dark = G*mass*(1-.046/.272)*f(x)/(f(c)*r)
    if np.any(x >= c) or np.any(dark <= 0):
        raise ValueError("Require positive enclosed dark mass inside R200")
    u = np.log10(q**2/(b+dark))
    return u, dark/(b+dark), r200, c, x, -.110+.4*tail/(1+tail)


def bound(r, b, q, masses):
    # log10 M and log10(c/c_fid) are the two independent parameters.
    lm = np.linspace(*np.log10(masses[::2]), N+1)
    dc = np.linspace(-.11, .11, N+1)
    u, frac, _, c, x, alpha = nfw(r, b, q, 10**lm[:, None, None], dc[None, :, None])
    if not (alpha.max() < 0 and alpha.min() >= -.11):
        raise ValueError("Invalid concentration slope")

    def slope(t):
        return (t/(1+t))**2/(np.log1p(t)-t/(1+t))
    # Both c and x decrease with M and increase with dc. S is decreasing.
    sx, sc = slope(x), slope(c)
    xl, xh = sx[:-1, 1:], sx[1:, :-1]
    dl, dh = np.maximum(0., xl-sc[1:, :-1]), xh-sc[:-1, 1:]
    # The dark speed fraction increases along either mesh axis.
    lo, hi = frac[:-1, :-1], frac[1:, 1:]
    mass_lo = lo*(1-xh/3+alpha[:-1]*dh)
    mass_hi = hi*(1-xl/3+alpha[1:]*dl)
    assert np.all(mass_lo > 0) and np.all(mass_lo <= mass_hi)

    def extrema(matrix, distance):
        # Each point lies within half a cell of a vertex in both directions.
        def variation(a, z):
            pos, neg = matrix.clip(min=0).T, matrix.clip(max=0).T
            return np.maximum(abs(a@pos+z@neg), abs(z@pos+a@neg))
        pad = ((lm[1]-lm[0])*variation(mass_lo, mass_hi)
               + (dc[1]-dc[0])*variation(lo*dl, hi*dh))/2 + 1e-12
        vals = abs(u@matrix.T)
        np.testing.assert_allclose(np.linalg.norm(vals, axis=-1), distance, rtol=2e-8, atol=1e-10)
        upper = max(np.linalg.norm(vals[i:i+N, j:j+N]+pad, axis=-1).max()
                    for i in (0, 1) for j in (0, 1))
        lower = min(np.linalg.norm(np.maximum(0., vals[i:i+N, j:j+N]-pad), axis=-1).min()
                    for i in (0, 1) for j in (0, 1))
        if lower > distance.min()+1e-11 or upper < distance.max()-1e-11:
            raise ValueError("Failed to enclose sampled distances")
        return dict(lower=float(lower), upper=float(upper))
    return u, extrema


def maps(r, w, cov):
    # Direct GLS fits and contrast covariance pseudoinverse, independent
    # of the original Cholesky, QR and SVD implementation.
    p = np.linalg.inv(cov)
    x = np.log10(r)
    design = np.vander((x-x.mean())/np.ptp(x), 3, increasing=True)
    np.testing.assert_allclose(w@design, 0., atol=2e-13)
    hat = []
    for order in range(1, 4):
        a = design[:, :order]
        hat.append(a@np.linalg.solve(a.T@p@a, a.T@p))
    k = w.T@np.linalg.pinv(w@cov@w.T, hermitian=True, rcond=1e-12)@w
    diag, vec = np.linalg.eigh(k)
    keep = diag > diag[-1]*1e-11
    if keep.sum() != {12: 5, 7: 2}[len(r)]:
        raise ValueError("Unexpected bend rank")
    bend = np.sqrt(diag[keep])[:, None]*vec[:, keep].T
    np.testing.assert_allclose(bend@cov@bend.T, np.eye(sum(keep)), atol=1e-10)
    def norm(z):
        return np.sqrt(((z@p)*z).sum(axis=-1))
    return hat, norm, k, bend, np.linalg.cholesky(p).T@(np.eye(len(r))-hat[2])


def limits(a):
    return dict(sample_min=float(a.min()), sample_max=float(a.max()))


def measure(group):
    r, b, q, w, v, err = (np.array(group[k]) for k in
                            ("r_kpc", "baryon_kms2", "qumond_kms", "rows", "speed_kms", "sigma_kms"))
    if not (np.all(np.diff(r)>0) and np.min([b,q,v-err,err])>0):
        raise ValueError("Invalid input")
    sigma = 2*err/(v*np.log(10))
    for phot, calib in group["photometry"].items():
        mass = calib["mass_msun"]
        u, extrema = bound(r, b, q, mass)
        fixed, _, rv, c, _, _ = nfw(r, b, q, mass[1], 0.)
        np.testing.assert_allclose([rv,c], [calib["nominal_r_kpc"],calib["nominal_c"]], rtol=1e-12)
        for label, corr in (("diagonal", np.eye(len(r))),
                            ("exponential_1kpc", np.exp(-abs(r[:, None]-r)))):
            hat, norm, k, bend, residual = maps(r, w, np.outer(sigma, sigma)*corr)
            def distances(gap):
                shape = norm(gap-gap@hat[0].T)
                slope = norm(gap@(hat[1]-hat[0]).T)
                smooth = norm(gap@(hat[2]-hat[1]).T)
                left = norm(gap-gap@hat[2].T)
                local = np.sqrt(((gap@k)*gap).sum(axis=-1))
                if np.min(left)<=0 or np.any(local > left+1e-10):
                    raise ValueError("Bends must lie in the residual space")
                np.testing.assert_allclose(shape**2, slope**2+smooth**2+left**2, rtol=2e-11)
                return dict(shape=shape, residual=left, bends=local, slope_in_shape=(slope/shape)**2,
                            nonquadratic_in_shape=(left/shape)**2, bend_in_shape=(local/shape)**2,
                            bend_in_nonquadratic=(local/left)**2)
            values = distances(u)
            result = {name:limits(a) for name,a in values.items()}
            for key, mat in (("bends", bend), ("residual", residual)):
                result[key].update(extrema(mat, values[key]))
            result["nominal"] = {name:float(a) for name,a in distances(fixed).items()}
            yield dict(galaxy=group["galaxy"], tracer=group["tracer"], **group["setting"], anchor=phot, covariance=label, **result)


def diagram(groups):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, FormatStrFormatter
    plt.rcParams.update({"font.size":9., "font.family":"serif", "mathtext.fontset":"stix",
                         "axes.labelsize":10, "legend.fontsize":9, "pdf.fonttype":42,
                         "xtick.labelsize":8.4, "ytick.labelsize":8.4, "axes.linewidth":.65})
    fig, axes = plt.subplots(2, 2, figsize=(6.93, 5.15))
    fig.subplots_adjust(left=.107, bottom=.088, right=.985, top=.99, hspace=.32, wspace=.30)
    selected = [g for g in groups if g["tracer"] == "sparc" or g["tracer"] == "cb1989" and
                g["setting"]==dict(height_kpc=.65, box_kpc=64, mesh=1024)]
    assert len(selected)==2
    for j, (group, name, phot) in enumerate(zip(selected, ("NGC 7793","DDO 154"),
            ("things_kroupa_ml_with_sparc_luminosity","sparc_m_l_0p5"), strict=True)):
        r,b,q,v,e = (np.array(group[k]) for k in
                     ("r_kpc", "baryon_kms2", "qumond_kms", "speed_kms", "sigma_kms"))
        mass = group["photometry"][phot]["mass_msun"][1]
        u = nfw(r,b,q,mass,0.)[0]
        scale = 1e6/(KPC*r*1.2e-10)
        g = np.log10(b*scale)
        obs = np.log10(v*v*scale)
        pred = np.log10(q*q*scale)
        err = 2*e/(np.log(10)*v)
        a, d = axes[:, j]
        qmark, = a.plot(g,pred,"o",color="#036e90",ms=5.,label="QUMOND",mec="white",mew=.3)
        nmark, = a.plot(g,pred-u,"^",color="#bc4c10",ms=4.5,label="Baryons + NFW",mec="white",mew=.3)
        omark = a.errorbar(g,obs,err,fmt="o",c="0.14",ms=3.,mfc="white",mew=.7,lw=.7,
                           capsize=1.5,label="Observed")
        a.set_xlabel(r"$\log_{10}(g_{\rm bar}/a_0)$",labelpad=1)
        a.set_ylabel(r"$\log_{10}(g/a_0)$",labelpad=1)
        a.margins(x=.09)
        lo = min((obs-err).min(),pred.min(),(pred-u).min())
        hi = max((obs+err).max(),pred.max(),(pred-u).max())
        a.set_ylim(lo-.1*(hi-lo),hi+.55*(hi-lo))
        a.text(.04,.95,name,ha="left",va="top",transform=a.transAxes)
        a.legend(handles=[omark,qmark,nmark],loc="upper right",frameon=False,handlelength=1.,handletextpad=.35,
                 borderaxespad=.55,borderpad=0.,labelspacing=.10)
        a.yaxis.set_major_locator(MaxNLocator(nbins=5))
        a.xaxis.set_major_locator(MaxNLocator(nbins=4))
        a.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        a.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))

        x = np.log10(r)
        line = np.geomspace(r.min(), r.max(), 201)
        for deg, color, ls, lab in [(1,"#a35a18","--","Linear"),(2,"#036e90","-","Quadratic")]:
            poly = np.polynomial.Polynomial.fit(x,u,deg,w=1/err)
            d.plot(line,poly(np.log10(line)),c=color,ls=ls,lw=1.35,label=lab)
        d.plot(r,u,"o",mfc="white",mec="#1c2226",ms=4.,mew=.95,label="Model difference")
        lo,hi = d.get_ylim()
        d.set_ylim(lo-.02*(hi-lo),hi+.45*(hi-lo))
        d.text(.04,.95,name,ha="left",va="top",transform=d.transAxes)
        d.legend(loc="upper right",frameon=False,handlelength=1.5,handletextpad=.4,
                 borderaxespad=.55,borderpad=0.,labelspacing=.1)
        d.set_ylabel(r"$\log_{10}(g_{\rm Q}/g_{\rm NFW})$",labelpad=1)
        d.set_xlabel(r"$R\ \mathrm{(kpc)}$",labelpad=1)
        d.yaxis.set_major_locator(MaxNLocator(nbins=5))
        d.xaxis.set_major_locator(MaxNLocator(nbins=5))
        for ax in (a, d):
            ax.tick_params(direction="in", top=True, right=True, width=.6)
    fig.savefig("pilot_rar.pdf",metadata={"CreationDate":None, "ModDate":None})
    plt.close(fig)


def main():
    groups = json.loads(Path("rings.json").read_text())
    records = [m for group in groups for m in measure(group)]
    assert len(records)==68
    with open("distances.json","x") as f:
        json.dump(records, f, indent=2, allow_nan=False)
    summary = {}
    for tracer in ("sparc", "cb1989", "circular"):
        for label in ("diagonal", "exponential_1kpc"):
            rows = [r for r in records if r["tracer"]==tracer and r["covariance"]==label]
            assert len(rows)==(2 if tracer=="sparc" else 16)
            summary[tracer+"_"+label] = {key: {stat: (min if stat in ("lower", "sample_min") else max)(
                row[key][stat] for row in rows) for stat in rows[0][key]} for key in (
                "shape","residual","bends","slope_in_shape","nonquadratic_in_shape",
                "bend_in_shape","bend_in_nonquadratic")}
            limits_b = summary[tracer+"_"+label]["bends"]
            # Equal-prior, known means and common Gaussian covariance only.
            summary[tracer+"_"+label]["fixed_pair_ideal_correct"] = {
                k: (1+erf(v/(2*sqrt(2))))/2 for k,v in limits_b.items()}
    with open("summary.json","x") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
    diagram(groups)


if __name__ == "__main__":
    main()
