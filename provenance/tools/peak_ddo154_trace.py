"""Shoot cold trajectories from circular initial conditions to common sky positions."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator
from peak_ddo154_los import check, r, projected
from disc_linear_response import RATE, MYR

FINE = '1792490'
REF = json.loads(Path("response.json").read_text())["cases"][FINE]
rotation = PchipInterpolator(r, REF["speed_kms"])


def grid(path, name):
    data = np.fromfile(path/(name+".bin"), dtype="<f8").reshape(-1, 9)
    x, y, z = [np.unique(data[:, i]) for i in range(3)]
    check(z*256, [-.03125, .03125], rtol=0., atol=0.)
    for axis in (x, y):
        check(np.diff(axis)*256, .0625, rtol=0., atol=0.)
        assert axis[0]*256 < -8 and axis[-1]*256 > 8
    order = np.lexsort((data[:, 2], data[:, 1], data[:, 0]))
    return (x*256, y*256), data[order, 3:7].reshape(len(x), len(y), 2, 2, 2).mean(axis=2)


def acceleration(path, branch, model):
    length, unit_time = np.loadtxt(path/"source.txt")[:2]
    ab, before = grid(path, "disc")
    xy, after = grid(path, branch)
    check(ab, xy, atol=0., rtol=0.)
    # External perturbation in the frame accelerating with the field at the origin.
    f = (before-after)[:, :, model]*length/unit_time**2*MYR/1.e5
    field = RegularGridInterpolator(xy, f, bounds_error=True)
    center = field([[0., 0.]])[0]
    return lambda x: field(x)-center


def trace(a, t, nt, angles, scale):
    # The unperturbed endpoint coordinates parameterize the initial circular flow.
    # Work in (R, phi, v_R, v_phi), using km/s, kpc and Myr.
    ang = np.arange(angles)*2*np.pi/angles
    rr, pp = [x.ravel() for x in np.meshgrid(r, ang, indexing="ij")]
    def rhs(state):
        radius, theta, u, v = state
        c, s = np.cos(theta), np.sin(theta)
        ax, ay = (scale*a(np.column_stack((radius*c, radius*s)))).T
        return np.array([RATE*u, RATE*v/radius,
                         RATE*(v*v-rotation(radius)**2)/radius+c*ax+s*ay,
                         -RATE*u*v/radius+c*ay-s*ax])
    h = t/nt
    x, y = rr.copy(), pp.copy()
    for i in range(20):
        initial = rotation(x)
        state = np.array([x, y-t*RATE*initial/x, np.zeros_like(x), initial])
        for _ in range(nt):
            k1 = rhs(state)
            k2 = rhs(state+.5*h*k1)
            k3 = rhs(state+.5*h*k2)
            k4 = rhs(state+h*k3)
            state += h/6*(k1+2*k2+2*k3+k4)
        dr, dp = state[0]-rr, state[1]-pp
        residual = float(np.max(np.hypot(dr, dp*rr)))
        if residual < 1.e-9:
            break
        x -= dr
        y -= dp
    else:
        raise ValueError(("endpoint mismatch", residual))
    assert x.min() > .5 and x.max() < 8.5
    # Local inverse-map test on the *sampled* patch. Does not rule out other streams.
    def derivatives(v):
        w = v.reshape(len(r), -1)
        return np.gradient(w, r, axis=0), (np.roll(w, -1, 1)-np.roll(w, 1, 1))*angles/(4*np.pi)
    xr, xp = derivatives(x)
    yr, yp = derivatives(y-pp)
    jac = (xr*(1+yp)-xp*yr)*(x/rr).reshape(len(r), -1)
    assert np.all(jac > 0)
    vel = np.stack((state[2], state[3]-rotation(rr)), axis=-1).reshape(len(r), angles, 2)
    return vel, dict(iterations=i+1, residual_kpc=residual, min_sampled_jacobian=jac.min(),
                     max_radial_shift_kpc=abs(x-rr).max(), max_perturbation_kms=abs(vel).max(),
                     initial_radial_range_kpc=[x.min(), x.max()])


def pair(forces, time, nt, angles=64, scale=1.):
    (one, first), (two, second) = [trace(f, time, nt, angles, scale) for f in forces]
    coeff = np.fft.rfft((two-one)/scale, axis=1, norm="forward")
    return dict(third=projected(coeff, 3), first=projected(coeff, 1),
                single=first, pair=second)


def change(a, b, interior=False):
    region = slice(1, -1) if interior else slice(None)
    return max(np.max(abs(a["third"][k][region]-np.asarray(b["third"][k])[region]))
               for k in ("minimum", "maximum", "rms_orientation"))


def main(path):
    assert path.name.endswith("_"+FINE)
    # Zero forcing leaves a circular orbit at every target point.
    vel, _ = trace(lambda coords: np.zeros_like(coords), 100., 16, 32, 1.)
    check(vel, 0., atol=1.e-12)
    results = {}
    for j, name in enumerate(("newton", "qumond")):
        forces = [acceleration(path, key, j) for key in ("disc_one", "disc_pair")]
        results[name] = {}
        for t in (50, 100):
            main = pair(forces, t, 32)
            dense = pair(forces, t, 64, 128)
            d = dict(fine=dense, sampling_change=change(main, dense))
            if j == 1:
                linear = REF["times"][str(t)]
                weak = pair(forces, t, 32, 128, .01)
                for label, case in (("weak", weak), ("full", dense)):
                    d[label+"_change"] = change(case, linear)
                    d[label+"_interior_change"] = change(case, linear, True)
                d["weak_third"] = weak["third"]
            results[name][t] = d
            print(name, t, "peak", dense["third"]["maximum"].max(),
                  "outer", dense["third"]["minimum"][-1], dense["third"]["maximum"][-1],
                  {k:v for k,v in d.items() if k.endswith("change")}, flush=True)
    Path("trajectories.json").write_text(json.dumps(dict(cases=results, radii_kpc=r,
        scope="Static differential fields, cold tracers, common interpolated circular speed. "
              "Harmonic amplitudes divided by sin(i) in km/s. Boundary rings use extrapolation."),
        default=lambda v:v.tolist(), allow_nan=False, indent=2)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
