"""Missing Newtonian forcing of a fixed comoving patch in the z=99 GR baryon seed."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.special import spherical_jn

from peak_external_field import A, C, H, OMEGA, N
from qumond_parent_spectra import spline

R = 4*25/N
KBOX = 2*np.pi/25


def response2(x):
    # Isotropic mean square of sum_i u_i sin(x u_i)/3 for unit wavevector u.
    # Diagonal terms use <u_i^2 cos(2x u_i)> = (j0-2j2)/3.
    # Each off-diagonal term contributes j2(sqrt(2) x)/2.
    y = 2*x
    one_minus_j0 = y**2*(1/6-y**2*(1/120-y**2*(1/5040-y**2/362880)))
    return (one_minus_j0+2*spherical_jn(2,y))/18+spherical_jn(2,np.sqrt(2)*x)/3


def check_angles():
    z,w = np.polynomial.legendre.leggauss(24)
    phi = np.arange(64)*2*np.pi/64
    r = np.sqrt(1-z[:,None]**2)
    u = np.stack(np.broadcast_arrays(r*np.cos(phi),r*np.sin(phi),z[:,None]))
    for x in np.geomspace(1.e-6,KBOX*R,16):
        radial = (u*np.sin(u*x)).mean(axis=0)
        np.testing.assert_allclose(w @ (radial**2).mean(axis=1)/2,response2(x),rtol=1.e-11,atol=0)


def measure(q, previous):
    meta = json.loads((q/"normalization.json").read_text())
    np.testing.assert_allclose([meta[key] for key in ("redshift","omega_m","omega_b","h")],
                               [1/A-1,OMEGA,OMEGA,H],atol=0,rtol=1.e-12)
    table = np.loadtxt(q/"transfer_z99.dat")
    ref = json.loads(previous.read_text())["n256_cutNone"]["newton"]
    results = []
    for lower in (1.1e-5,2*np.pi/3200,2*np.pi/1600,2*np.pi/800,.01,.02,.05,.1):
        logk = np.linspace(np.log(lower),np.log(KBOX),65537)
        k = np.exp(logk)
        # MUSIC uses (2 pi / box)^3 pnorm k^ns T^2 per Fourier mode.
        variance = 4*np.pi*meta["force_pnorm"]*k**(3+meta["nspec"])*spline(table,2,k)**2
        g2 = variance*(C/(H*k))**2
        integrands = np.array([variance,g2,g2*response2(k*R)])
        full = simpson(integrands,x=logk)
        coarse = simpson(integrands[:,::2],x=logk[::2])
        np.testing.assert_allclose(full,coarse,rtol=1.e-7,atol=0)
        delta,gravity,compression = np.sqrt(full)
        # Leading small-aperture relation from the divergence of the peculiar field.
        approx = C*(R/H)*delta/3
        np.testing.assert_allclose(compression,approx,rtol=.002,atol=0)
        results.append(dict(kmin=lower,density_rms=delta,vector_rms=gravity,
                            inward_std=compression,small_radius_limit=approx,
                            vector_ratio=gravity/ref["rms"],inward_ratio=compression/ref["mean_inward"]))
        print(lower,gravity,compression,gravity/ref["rms"],compression/ref["mean_inward"],file=sys.stderr)
    return dict(radius_mpc_h=R,kmax=KBOX,reference=ref,bands=results)


if __name__ == "__main__":
    check_angles()
    print(json.dumps(measure(*map(Path,sys.argv[1:])),indent=2,allow_nan=False))
