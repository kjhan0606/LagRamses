"""Feasible spherical halo forecasts for the two dwarfs at the ACS distance."""
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

from rar_vpower import columns, verify, Z, REQUIRED


def innovations(values, rho):
    """Apply the inverse Cholesky factor for unit-variance AR(1) noise."""
    result = values.copy()
    result[1:] = (values[1:] - rho*values[:-1])/np.sqrt(1-rho*rho)
    return result


def fit_profile(profile, index, rho):
    fit = profile["convex"]
    r, q, b, err = (np.array(profile[k]) for k in ("r", "q", "b", "s"))
    a, h, w = (np.array(fit[k]) for k in ("scales", "coefficients", "dual"))
    K = columns(r, a, "convex")
    speed = np.sqrt(b+K@h)
    np.testing.assert_allclose(speed, fit["speed"], rtol=2e-12)
    if rho == 0:
        lo, hi = verify(r, q, b, err, a, h, w, "convex")
        assert lo == fit["lo"] and hi == fit["hi"]
    else:
        # Optimise only the nonnegative weights. Each trial remains an
        # admissible member of the continuous convex-density halo family.
        norm = np.max(K, axis=0)
        A = K / norm
        def residual(x):
            return innovations((np.sqrt(b+A@x)-q)/err, rho)
        def jacobian(x):
            return innovations(A / (2*err*np.sqrt(b+A@x))[:, None], rho)
        opt = least_squares(residual, h*norm, jac=jacobian, bounds=(0,np.inf),
                            x_scale="jac", ftol=1e-12, gtol=1e-12, xtol=1e-12)
        assert opt.success and np.all(opt.x >= 0)
        if np.linalg.norm(opt.fun) < np.linalg.norm(residual(h*norm)):
            h = opt.x/norm
        delta = (np.sqrt(b+K@h)-q)/err
        cov = rho**np.abs(np.arange(len(r))[:,None]-np.arange(len(r)))
        hi = np.linalg.norm(innovations(delta, rho))
        np.testing.assert_allclose(hi**2, delta@np.linalg.solve(cov, delta), rtol=1e-10, atol=1e-18)
        lo = None
    # Directly evaluate the homologous DDO 47 halo on the ACS grid.
    scale = 8.04/5.2 if profile["galaxy"]=="DDO47" else 1.
    shifted_speed = np.sqrt(scale*b+columns(scale*r, scale*a, "convex")@(h/scale))
    shifted_err = innovations((shifted_speed-np.sqrt(scale)*q)/err, rho)
    np.testing.assert_allclose(np.linalg.norm(shifted_err), np.sqrt(scale)*hi, rtol=1e-9, atol=2e-12)
    return dict(row=index,galaxy=profile["galaxy"],window=profile["window"],rho=rho,
                scales_kpc=a.tolist(),coefficients=h.tolist(),upper=float(hi),lower=lo)


def main():
    data=json.loads(Path("fits.json").read_text())
    fits=[fit_profile(f, i, rho) for i,f in enumerate(data)
          if f["galaxy"] in ("DDO47","DDO133") and f["grid"]=="fine"
          for rho in (0.,0.5,0.9)]
    assert len(fits)==132
    Path("feasible_haloes.json").write_text(json.dumps(fits,allow_nan=False)+"\n")
    rows=[]
    for distance, window, rho in product((5.2,7.2,8.04,8.8),("outer","broad"),(0.,.5,.9)):
        selected=[f for f in fits if f["window"]==window and f["rho"]==rho]
        left,right=([f for f in selected if f["galaxy"]==g] for g in ("DDO47","DDO133"))
        assert len(left)==6 and len(right)==16
        upper=[np.hypot(np.sqrt(distance/5.2)*a["upper"],b["upper"]) for a,b in product(left,right)]
        i=int(np.argmax(upper))
        D=upper[i]
        if distance==5.2 and rho==0:
            baseline={"outer":.43928668916199026,"broad":1.24553314605797}
            np.testing.assert_allclose(D,baseline[window],rtol=2e-13)
        rows.append(dict(distance_mpc=distance,window=window,rho=rho,configurations=len(upper),
                         max_distance_upper_kms=D,power_upper_at_1kms=ndtr(D-Z),
                         sigma_ceiling_90power_kms=D/REQUIRED,
                         row47=left[i//len(right)]["row"],row133=right[i%len(right)]["row"]))
    with open("joint.csv","x",newline="") as f:
        writer=csv.DictWriter(f,rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
