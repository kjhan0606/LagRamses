"""Exact two-shock and expansion-fan comparison in supercomoving coordinates."""
from pathlib import Path
from math import fsum
import csv
import json
import numpy as np

G = 5./3.


def primitive(q):
    return q[:, 0], q[:, 2] - .5*q[:, 1]**2/q[:, 0]


def solution(r, u, speed, dt):
    """Pressure is (gamma-1)u. D is the speed of the shock in the incident frame."""
    p = (G-1.)*u
    sound = np.sqrt(G*p/r)
    h = (G+1.)*speed/4.
    D = h + np.hypot(h, sound)
    s = D-speed
    cstar = sound - (G-1.)*speed/2.
    if not (cstar > 0 and s > 0 and speed > 0 and dt > 0 and (D+sound)*dt < .5):
        raise ValueError("Vacuum or wave interaction requires another solution")
    post_r = r*D/s
    post_p = p + r*speed*D
    post_u = post_p/(G-1.)
    mach = D/sound
    ratio = (G+1.)*mach**2/((G-1.)*mach**2+2.)
    np.testing.assert_allclose([post_r/r, post_p/p],
                               [ratio, (2.*G*mach**2-(G-1.))/(G+1.)], atol=0, rtol=1e-13)
    np.testing.assert_allclose([r*D, p+r*D**2, G*u/r+.5*D**2],
                               [post_r*s, post_p+post_r*s**2, G*post_u/post_r+.5*s**2],
                               atol=0., rtol=1e-13)
    jump = np.log(post_u/u)-G*np.log(post_r/r)
    assert jump > 0
    # Fan pressure scales as the fifth power of sound speed for gamma=5/3.
    hratio = cstar/sound
    fan_U = u * (cstar*hratio**5 + 4.*sound*(1.-hratio**6)/6.)
    du = 2.*dt * ((post_u-u)*s + fan_U - u*(speed+sound))
    return dict(sound=sound, D=D, mach=mach, s=s, cstar=cstar, post_r=post_r, post_u=post_u,
                jump=jump, exact_S=2.*dt*D*jump, exact_U=u+du, shock=s*dt, head=(sound+speed)*dt)


def integrate(n, r, u, speed, dt, params):
    """Integrate the exact mass, momentum and total energy before recovering heat."""
    sound, cstar = params["sound"], params["cstar"]
    # The solution on [0,1/2] runs from fan centre to the left shock.
    tail, head, front = cstar*dt, params["head"], .5-params["shock"]
    xi, wt = np.polynomial.legendre.leggauss(4)
    values = np.zeros((n//2, 4))
    for i in range(n//2):
        a, b = i/n, (i+1)/n
        cuts = [a] + [t for t in (tail, head, front) if a < t < b] + [b]
        for l, h in zip(cuts[:-1], cuts[1:]):
            x = (l+h+(h-l)*xi)/2.
            if h <= tail:
                v = 0.*x
                cs = cstar+v
            elif h <= head:
                v = 2.*(x/dt-cstar)/(G+1.)
                cs = cstar+(G-1.)*.5*v
            else:
                v = np.full_like(x, speed)
                cs = np.full_like(x, sound)
            d, heat = r*(cs/sound)**3, u*(cs/sound)**5
            if l >= front:
                d[:], heat[:], v[:] = params["post_r"], params["post_u"], 0.
            q = np.column_stack((d, d*v, heat+.5*d*v**2, heat))
            values[i] += .5*n*(h-l)*(wt @ q)
    a = np.vstack((values, values[::-1]*[1., -1., 1., 1.]))
    np.testing.assert_allclose(a.mean(0), [r, 0., u+.5*r*speed**2, params["exact_U"]],
                               atol=1.e-14*r, rtol=2.e-13)
    return a


def population(x, idx, sizes, vol, r, u, params, speed, dt):
    d, e = x[:, :2].T
    measure = lambda rho, U: vol*rho/r*(np.log(U/u)-G*np.log(rho/r))
    states = np.empty((len(x), 4))
    n = sizes.min()
    for m in (n, 2*n):
        select = sizes == m
        avg = integrate(m, r, u, speed, dt, params)
        states[select] = avg[idx[select]]
    dbar, ebar = primitive(states)
    target = params["exact_S"]
    assert target > 0 and ebar.min() > 0.
    sim, filtered = measure(d, e), measure(dbar, ebar)
    assert fsum(filtered) >= target - 3.e-13
    # The central slab encloses both shocks and no part of the fan.
    assert params["shock"] < 3./16. and params["head"] < 5./16.
    slab = abs((idx+.5)/sizes-.5) < 3./16.
    assert fsum(vol[slab]) == 3./8.
    assert not np.any(vol <= 0.)
    np.testing.assert_allclose(fsum(vol*states[:, 3]), params["exact_U"], atol=1.e-15, rtol=2.e-13)
    np.testing.assert_allclose(fsum(vol*states[:, 0]), r, atol=1.e-15, rtol=2.e-13)
    return dict(shock_cells=n*params["shock"], upstream_mach=params["mach"],
                D=params["D"], s=params["s"], c=params["sound"], cstar=params["cstar"],
                shock_x=params["shock"], fan_head=params["head"], jump=params["jump"],
                continuum_S=target, projected_S=fsum(filtered), measured_S=fsum(sim),
                centre_S=fsum(sim[slab]), projected_centre_S=fsum(filtered[slab]),
                entropy_relative=fsum(sim)/target, centre_relative=fsum(sim[slab])/target,
                continuum_heat=params["exact_U"]/u-1., projected_heat=fsum(ebar*vol)/u-1.,
                pressure_L1=fsum(vol*np.abs(e-ebar))/fsum(vol*ebar),
                density_L1=fsum(vol*np.abs(d-dbar))/r,
                low_entropy_mass=fsum(vol[sim < -1e-10*vol]*d[sim < -1e-10*vol])/r)


def audit(path, n, box, kind, beta):
    with np.load(path) as data:
        first, final, clock, h, end = (data[key] for key in ("first", "last", "clock", "history", "end"))
    assert h.shape == (120, 5, 2, 9) and clock.shape == (121, 4)
    assert np.all(np.diff(clock, axis=0)>0) and np.isfinite(h).all()
    lev, key = first[:, :2].astype(int).T
    m = 2**lev
    assert m.min() == n and m.max() == 2*n
    vol, index = 8.**(-lev), key % m
    assert fsum(vol) == 1.
    dt = clock[-1, 2]-clock[0, 2]
    start = first[:, 2:]
    r, u = [fsum(vol*col) for col in start[:, :2].T]
    vel = abs(start[:, 2]/start[:, 0])
    U = fsum(vol*vel)
    np.testing.assert_allclose(vel, U, atol=0., rtol=1e-11)
    stats = dict(kind=kind, n=n, box=box, beta=beta, dt=dt, z=1./clock[-1, 1]-1.)
    def totals(y):
        d, e = y[:, :2].T
        assert (d>0.).all() and (e>0.).all()
        k = .5*(y[:, 2:]**2).sum(axis=1)/d
        return np.array([fsum(vol*x) for x in (d, e, k, e+k)])
    early, late = totals(start), totals(final)
    np.testing.assert_allclose(late[0], r, rtol=2.e-12, atol=0.)
    for value, rows in [(early, h[0, 0]), (late, end)]:
        np.testing.assert_allclose(value[[0, 1, 3]], rows[:, [0, 5, 4]].sum(0), atol=0., rtol=5.e-12)
    changes = (h[:, 3, :, 5] - h[:, 2, :, 5]).sum(1)
    net = fsum(changes)
    flux = fsum((h[:, 2, :, 5] - h[:, 1, :, 5]).ravel())
    np.testing.assert_allclose([late[3]-early[3], late[1]-u], [net, net+flux], atol=3.e-10*u, rtol=0.)
    if not beta:
        assert max(abs(changes))/u < 3.e-11
    stats.update(energy_drift=late[3]/early[3]-1., correction=net/u, heat=late[1]/u-1.,
                 correction_first=changes[0]/u, transport=flux/u)
    if kind == "collision":
        np.testing.assert_allclose(start[:, 2]/r, np.where(index < m//2, U, -U), atol=0., rtol=1e-11)
        assert np.max(abs(start[:, 3:])) == 0.
        params = solution(r, u, U, dt)
        stats.update(population(final, index, m, vol, r, u, params, U, dt))
    else:
        assert kind == "shear"
        theta = 4.*np.pi*((index+.5)/m-U*dt)
        ref = U*np.column_stack((np.ones_like(theta), np.cos(theta), np.sin(theta)))
        err = np.sum((final[:, 2:]/final[:, 0, None]-ref)**2, axis=1)
        stats.update(velocity_L2=np.sqrt(fsum(vol*final[:, 0]*err)/r)/U,
                     density_L1=fsum(vol*abs(final[:, 0]-r))/r,
                     measured_S=fsum(vol*final[:, 0]/r*(np.log(final[:, 1]/u)-G*np.log(final[:, 0]/r))))
    return stats, clock, first


def main():
    rows = []
    clock = None
    for n in (16, 32):
        for box in (2, 32):
            for kind in ("collision", "shear"):
                for beta in (0, 1):
                    tag = f"{kind}_{n}_{box}_b{beta}"
                    row, t, x = audit(Path(tag+".npz"), n, box, kind, beta)
                    if clock is None:
                        clock = t
                    np.testing.assert_array_equal(t, clock)
                    if beta == 0:
                        initial = x
                    np.testing.assert_array_equal(x, initial)
                    rows.append(row)
                    print(tag, " ".join(f"{k}={row[k]:.7g}" for k in
                          ("heat", "correction", "measured_S", "entropy_relative", "centre_relative") if k in row))
    for kind in ("collision", "shear"):
        records = [q for q in rows if q["kind"] == kind]
        with open(kind+".csv", "x", newline="") as f:
            w = csv.DictWriter(f, records[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(records)
    print("Checked 16 histories and matched initial states, clocks, energy, mass and waves.")


if __name__ == "__main__":
    main()
