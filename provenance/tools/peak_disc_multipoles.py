"""Isolated axisymmetric QUMOND acceleration for the thick Gaussian fixture."""
import csv
import numpy as np
from scipy.special import roots_legendre, eval_legendre

sigma = 100000/.6736/2**17
gm = 4.30091727e-6*9.27517e9
a0 = 1.2e-8*3.08e21/1e10  # same rounded Mpc as the Fortran run


def nodes(n):
    x, w = roots_legendre(n)
    return (1+x)/2, w/2


def gradient(r, mu, q, order):
    """Newtonian potential gradient in cylindrical components."""
    u, w = nodes(order)
    scale = np.minimum(1., 14*sigma/r)
    u = u[None, :]*scale[:, None]
    den = 1-(1-q*q)*u*u
    z = r[:, None]*mu
    R = r[:, None]*np.sqrt(1-mu**2)
    integrand = np.exp(-.5*(u[:, None, :]/sigma)**2*(
        R[:, :, None]**2 + z[:, :, None]**2/den[:, None, :]))
    coeff = gm*np.sqrt(2/np.pi)/sigma**3*scale[:, None]*w*u*u/np.sqrt(den)
    return (R*np.einsum("ijk,ik->ij", integrand, coeff),
            z*np.einsum("ijk,ik->ij", integrand, coeff/den))


def solve(radius, q, lmax, order, gradient=gradient):
    mu, w = nodes(order)
    x, wx = nodes(order)
    ell = np.arange(2, lmax+1, 2)[:, None]
    p = eval_legendre(ell, mu)
    # sin(theta)*dP/dmu, for projection on grad_Omega P.
    dp = ell*(eval_legendre(ell-1, mu)-mu*p)/np.sqrt(1-mu**2)
    gr, gz = gradient(np.array([radius]), np.array([0.]), q, order)
    direct = gr.item()
    r = np.r_[radius*x, radius/x]
    R, Z = gradient(r, mu, q, order)
    radial = R*np.sqrt(1-mu**2)+Z*mu
    polar = R*mu-Z*np.sqrt(1-mu**2)
    # Integrate div(F) by parts in the interior and exterior radial Green integrals.
    # The local radial flux includes the monopole. The remaining terms start at l=2.
    def projected(factor, local):
        fr = (p*w) @ (radial*factor).T
        ft = -(dp*w) @ (polar*factor).T/(ell*(ell+1))
        inside = (fr[:, :order]+(ell+1)*ft[:, :order])*x**(ell+1)
        outside = (fr[:, order:]-ell*ft[:, order:])*x**(ell-2)
        correction = np.sum(ell*(ell+1)*eval_legendre(ell, 0.)*(inside+outside)*wx)
        return local-correction
    linear = projected(1., direct)
    nu = .5+np.sqrt(.25+a0/np.hypot(R, Z))
    algebraic = direct*(.5+np.sqrt(.25+a0/direct))
    return direct, linear, projected(nu, algebraic), algebraic


if __name__ == "__main__":
    data = np.genfromtxt("curves.tsv", delimiter="\t", names=True)
    levels = [data[data["level"] == l] for l in (19, 20, 21)]
    assert all(len(v)==6 for v in levels)
    with open("comparison.tsv", "x") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow("kpc vN vQ algebraic_v linear_error quad_change trunc_change err19 err20 err21".split())
        for i, radius in enumerate(levels[-1]["radius_kpc"]):
            for v in levels:
                assert v["radius_kpc"][i] == radius
            _, _, spherical, expected = solve(radius, 1., 24, 64)
            np.testing.assert_allclose(spherical, expected, rtol=1e-10)
            _, _, low, _ = solve(radius, .25, 64, 144)
            _, _, mid, _ = solve(radius, .25, 128, 144)
            gn, linear, gq, alg = solve(radius, .25, 128, 192)
            vn, vq, va = np.sqrt(radius*np.array([gn, gq, alg]))
            np.testing.assert_allclose(vn, levels[-1]["Newton_ref_kms"][i], rtol=1e-10)
            np.testing.assert_allclose(linear, gn, rtol=1e-8)
            np.testing.assert_allclose(mid, gq, rtol=1e-7)
            writer.writerow([radius, vn, vq, va, linear/gn-1, np.sqrt(mid/gq)-1, np.sqrt(low/mid)-1,
                             *[v["QUMOND_kms"][i]/vq-1 for v in levels]])

    table = np.genfromtxt("comparison.tsv", names=True)
    r = table["kpc"][-3:]
    np.testing.assert_allclose(r, [1.77, 2.18, 2.57])
    x = np.log10(r)
    f = (x[1]-x[0])/(x[2]-x[0])
    weights = np.array([f-1, 1., -f])
    np.testing.assert_allclose([weights.sum(), weights@x], 0., atol=1e-14)
    with open("shape.tsv", "x") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["method", "contrast_dex", "offset_dex"])
        reference = weights@np.log10(table["vQ"][-3:]**2/r)
        for method, v in [("isolated128", table["vQ"]), ("isolated64", table["vQ"]*(1+table["trunc_change"])),
                          ("algebraic", table["algebraic_v"]),
                          *[(f"L{l}", d["QUMOND_kms"]) for l, d in zip((19, 20, 21), levels, strict=True)]]:
            contrast = weights@np.log10(v[-3:]**2/r)
            writer.writerow([method, contrast, contrast-reference])
