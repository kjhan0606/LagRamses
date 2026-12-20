"""Finite-time response of a pressureless circular disc to the static split experiment."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.integrate import solve_ivp
from peak_ddo154_rings import KPC, r, sample_planes
from peak_ddo154_split import even, polar

MYR = 31557600. * 1.e6
RATE = MYR * 1.e5 / KPC  # (km/s)/kpc to Myr^-1
TIMES = (10, 25, 50, 100)
check = np.testing.assert_allclose


def response(f, omega, shear, t):
    """Integrate the linearized Euler equations along unperturbed characteristics.

    f has Fourier coefficients of physical accelerations in km/s per Myr.
    u and v are Eulerian perturbations at fixed radius in km/s.
    """
    k = np.sqrt(2*omega*shear)
    assert np.all(k > 0)
    m = np.arange(f.shape[1])
    def integral(w):
        phase = .5*t*w
        return t*np.sinc(phase/np.pi)*np.exp(-1j*phase)
    lo = integral(omega[:, None]*m-k[:, None])
    hi = integral(omega[:, None]*m+k[:, None])
    c, s = (lo+hi)/2, (lo-hi)/(2j*k[:, None])
    a, b = f[..., 0], f[..., 1]
    return np.stack((c*a+2*omega[:, None]*s*b, c*b-shear[:, None]*s*a), axis=-1)


def projected(uv, n):
    # In fixed azimuth theta, the projected velocity divided by sin(i) is
    # u sin(theta-alpha) + v cos(theta-alpha). A harmonic has amplitude 2|C_n|.
    u, v = uv[..., 0], uv[..., 1]
    left = v[:, n-1]-1j*u[:, n-1]
    right = v[:, n+1]+1j*u[:, n+1]
    return dict(minimum=abs(abs(left)-abs(right)), maximum=abs(left)+abs(right),
                aligned=abs(left+right), transverse=abs(left-right),
                rms_orientation=np.hypot(abs(left), abs(right)),
                lower_mode=abs(left), upper_mode=abs(right))


def controls():
    # Exact resonance (solid-body rotation) and differential rotation.
    omega = np.array([.02, .03])
    shear = np.array([.04, .025])
    f = np.random.default_rng(434).normal(size=(2, 9, 2))*(.01+.007j)
    f[:, 0] = f[:, 0].real
    f[:, 1::2] = 0
    t = 100.
    out = response(f, omega, shear, t)
    check(response(f, omega, shear, 0.), 0., atol=0.)
    def rhs(time, y):
        u, v = y.reshape(f.shape).transpose(2, 0, 1)
        adv = -1j*omega[:, None]*np.arange(f.shape[1])
        return (np.stack((adv*u+2*omega[:, None]*v, adv*v-shear[:, None]*u), axis=-1)+f).ravel()
    ode = solve_ivp(rhs, (0., t), np.zeros(f.size, complex), method='DOP853',
                    rtol=1.e-12, atol=1.e-14)
    assert ode.success
    err = abs(out-ode.y[:, -1].reshape(out.shape)).max()
    assert err < 1.e-11
    angle = np.arange(512)*2*np.pi/512
    u, v = np.fft.irfft(out, n=len(angle), axis=1, norm="forward").transpose(2, 0, 1)
    # Fit away systemic velocity plus both first harmonics by least squares.
    for alpha, key in [(0., "aligned"), (np.pi/2, "transverse")]:
        x = angle-alpha
        design = np.stack([np.ones_like(x), np.cos(x), np.sin(x), np.cos(3*x), np.sin(3*x)], axis=1)
        los = u*np.sin(x)+v*np.cos(x)
        fit = np.linalg.lstsq(design, los.T, rcond=None)[0]
        check(np.hypot(*fit[3:]), projected(out, 3)[key], atol=1.e-13)
    # Only m=0 induces no third harmonic. A constant Cartesian acceleration cancels.
    f[:, 1:] = 0
    check(projected(response(f, omega, shear, t), 3)["maximum"], 0., atol=0.)
    check(even(polar(np.broadcast_to([1., -3.], (1, 512, 2)), angle)), 0., atol=2.e-15)
    return dict(max_ode_error_kms=err, exact_resonance=True, direct_ring_fits=True)


def run(path, prior):
    planes, theta, _, length, unit_time, _, _, dx, box, edge, _ = sample_planes(path)
    scale = length/unit_time**2/100
    check([dx*box*1000, box, edge], [prior[k] for k in ("dx_pc", "box_kpc", "edge_parameter_kpc")])
    g0 = polar(planes["disc"][:, :, 1]*scale, theta)[..., 0].mean(axis=1)
    check(g0, prior["disc_mean_ms2"], rtol=1.e-12, atol=0)
    speed = np.sqrt(g0*r*KPC/1.e8)
    omega = speed/r*RATE
    shear = omega+PchipInterpolator(r, speed).derivative()(r)*RATE
    alternate = omega+np.gradient(speed, r, edge_order=2)*RATE
    result = dict(speed_kms=speed, omega_per_myr=omega, shear_per_myr=shear,
                  dx_pc=dx*box*1000, times={})
    # Minus the potential gradient. Use the same background circular speed
    # in both calculations, equivalent to adding a common radial Newtonian force.
    delta = (planes["disc_one"]-planes["disc_pair"])*scale
    for j, model in enumerate(("newton", "qumond")):
        force = even(polar(delta[:, :, j], theta))
        check(-force[..., 0].mean(axis=1)/g0, prior[model]["mean_fraction"], atol=1.e-13)
        f = np.fft.rfft(force*MYR/1000, axis=1, norm="forward")
        half = np.fft.rfft(force[:, ::2]*MYR/1000, axis=1, norm="forward")
        for t in TIMES:
            uv = response(f, omega, shear, t)
            third = projected(uv, 3)
            if j == 0:
                result["times"][t] = dict(newton_max_third=third["maximum"].max())
                assert third["maximum"].max() < 1.e-4
                continue
            d = result["times"][t]
            d.update(first=projected(uv, 1), third=third, fifth=projected(uv, 5),
                     radial_mean=uv[:, 0, 0].real, tangential_mean=uv[:, 0, 1].real)
            for key, data, slope in (("half_angles", half, shear), ("slope_change", f, alternate)):
                comp = projected(response(data, omega, slope, t), 3)
                d[key] = max(abs(comp[k]-third[k]).max() for k in third)
    return result


if __name__ == "__main__":
    ref = json.loads(Path("split.json").read_text())
    check(r, ref["radii_kpc"], atol=0, rtol=0)
    cases = {}
    tests = controls()
    for path in map(Path, sys.argv[1:]):
        key = path.name.split("_")[-1]
        cases[key] = run(path, ref["cases"][key])
    assert cases.keys() == ref["cases"].keys()
    changes = []
    for pair in ref["spacing"]:
        left, right = pair["left"], pair["right"]
        shift = {}
        for t in TIMES:
            a, b = [cases[j]["times"][t]["third"] for j in (left, right)]
            shift[t] = max(abs(a[k]-b[k]).max() for k in ("minimum", "maximum", "rms_orientation"))
        changes.append(dict(left=left, right=right, max_change_kms=shift))
        print("mesh", left, right, shift)
    for t, d in cases["1792490"]["times"].items():
        a = d["third"]
        print(t, "outer min max", a["minimum"][-1], a["maximum"][-1],
              "peak", a["maximum"].max(), "r", r[a["maximum"].argmax()],
              "n5", d["fifth"]["maximum"].max(), "Newton", d["newton_max_third"],
              "angular", d["half_angles"], "slope", d["slope_change"])
    Path("response.json").write_text(json.dumps(dict(
        units="km/s per sin(i), harmonic amplitudes, pair minus single", radii_kpc=r,
        tests=tests, cases=cases, resolution=changes,
        scope="Sudden static perturbation. Linear pressureless motion, uniform ring sampling. No beam or noise."),
        default=lambda x:x.tolist(), indent=2, allow_nan=False)+"\n")
