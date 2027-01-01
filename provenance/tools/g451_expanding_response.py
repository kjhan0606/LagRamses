"""G451 response to prescribed gravity during expansion at fixed initial contrast."""
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
from scipy.fft import set_workers
from scipy.integrate import quad

import g451_translation as t
from g451_curvature import AI, A0, constants, minus_divergence
from g451_direction_response import gas_mass
from peak_uniform_force import forces
from zoom_paired_ages import read_info


def weights(end, om, ol, ok, order):
    """Integrate a physical force in units of the quadratic initial prediction.

    x = a/ai. The Green function of d²/dt² + 2 H d/dt for zero initial
    displacement and velocity is x(t')² integral[t',tf] dt/x(t)².
    The physical spatial derivative at t' contributes one more factor 1/x(t').
    """
    if not (AI < end <= 1 and om > 0 and order > 0):
        raise ValueError("Invalid expansion interval or quadrature")
    upper = end / AI

    def clock(x):
        # The common factor ai**1.5/H0 cancels in the normalized weights.
        return math.sqrt(x / (om + ok*AI*x + ol*(AI*x)**3))

    duration = quad(clock, 1., upper, epsabs=1.e-15, epsrel=1.e-12)[0]
    nodes, w = np.polynomial.legendre.leggauss(order)
    nodes = 1. + (nodes + 1.)*(upper-1.)/2.
    for i, x in enumerate(nodes):
        tail = quad(lambda y: clock(y)/y**2, x, upper, epsabs=1.e-15, epsrel=1.e-12)[0]
        w[i] *= (upper-1.) * clock(x)*x*tail / duration**2
    if not np.all(np.isfinite(w) & (w > 0)):
        raise ValueError("Invalid time weights")
    return nodes, w


def source(rhs, rho, ext, x):
    """The periodic Newtonian field dilutes as x^-2 at fixed contrast."""
    scaled = rhs/x**2
    gn, gq, en, eq = forces(scaled, 1.)
    zero = minus_divergence(rho, gq-gn)
    other, imposed, e2, e3 = forces(scaled, 1., external=ext)
    np.testing.assert_array_equal(gn, other)
    return (zero, minus_divergence(rho, imposed-gq)), max(en, eq, e2, e3)


def score(measured, predicted, mask):
    actual = measured[mask]
    guess = predicted[mask]
    residual = guess-actual
    return dict(count=len(actual), mean_error=residual.mean(),
                raw_rms_ratio=np.linalg.norm(residual)/np.linalg.norm(actual),
                centered_rms_ratio=residual.std()/actual.std(),
                same_sign_count=int((actual*guess > 0).sum()),
                correlation=np.corrcoef(actual, guess)[0, 1])


def inputs():
    base = t.read("curvature.json")
    field = t.read("direction.json")
    ctrl = t.read("controls.json")
    plus = t.read("measurement.json")
    assert ctrl["matched"] == 321
    assert all(row["force_calls"] == 321 and row["step"] == 160 for row in (ctrl["q"], ctrl["n"], plus))
    assert plus["label"] == "p1"
    ext = np.array(plus["field_cm_s2"])/(100*A0)
    orientation = base["full"]["orientation"]
    np.testing.assert_allclose(ext, np.array(orientation["e1"])*orientation["applied_in_a0"],
                               rtol=1.e-13, atol=0.)
    np.testing.assert_allclose([ctrl["q"]["f"]-ctrl["n"]["f"], plus["f"]-ctrl["q"]["f"]],
                               [base["target"]["measured"], field["target"]["actual"]],
                               rtol=0., atol=2.e-14)
    return base, field, ctrl, plus, ext


def evaluate(seed, zero, newton, imposed):
    base, field, ctrl, plus, ext = inputs()
    c = constants(zero)
    info = read_info(zero.with_name("info_00001.txt"))
    for path in (newton, imposed):
        assert read_info(path.with_name("info_00001.txt")) == info
        for key, value in constants(path).items():
            np.testing.assert_allclose(value, c[key], rtol=1.e-11, atol=0.)
    assert info["nstep_coarse"] == 160
    history = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    cells = np.column_stack([history["i"+d] for d in "xyz"]).astype(int)
    assert len(cells) == 2015
    window = t.Footprint(cells, t.SHAPE)
    banned = np.zeros(t.SHAPE, dtype=bool)
    banned[tuple(slice(i, j) for i, j in t.padded_extent(seed, "q").T)] = True
    outside = window.outside(banned)
    initial, density, flow = t.initial(seed, "q", window, history, outside, {})
    # Only store the target and the largest matched sample between solves.
    use = outside & t.close(density, max(t.WIDTHS)) & t.close(flow, max(t.WIDTHS))
    assert not use[t.ZERO]
    use[t.ZERO] = True
    masks = {str(w): (outside & t.close(density, w) & t.close(flow, w))[use] for w in t.WIDTHS}
    assert int(masks["0.05"].sum()) == 302137
    denom = initial[use]
    del initial, density, flow, outside, banned
    q = window.means(gas_mass(zero, ctrl["q"], [0., 0., 0.]))[use]
    n, meta = t.gas_grid(newton, "n", window)
    assert meta["step"] == 160
    measured = {"q_minus_n": (q-n[use])/denom}
    del n
    p = window.means(gas_mass(imposed, plus, plus["field_cm_s2"]))[use]
    measured["external_minus_q"] = (p-q)/denom
    np.testing.assert_allclose([a[0] for a in measured.values()],
                               [base["target"]["measured"], field["target"]["actual"]],
                               rtol=0., atol=2.e-14)
    raw, offset = t.grid(seed/"q/ics/level_008/ic_deltab", 99, 8, omega_m=t.OM["q"])
    assert not offset.any()
    delta = raw.T.astype(float)
    rhs = (delta-delta.mean())*c["rhs_factor"]
    rho = 1.+delta
    del delta, raw

    errors = []
    def sample(x):
        terms, err = source(rhs, rho, ext, x)
        errors.append(err)
        return np.stack([window.means(term*c["factor"])[use]/denom for term in terms])

    static = sample(1.)
    np.testing.assert_allclose(static[:, 0], [base["target"]["predicted"], field["target"]["predicted"]],
                               rtol=1.e-9, atol=1.e-15)
    predictions = {"quadratic": static}
    rules = {}
    for order in (4, 8):
        nodes, w = weights(*(info[k] for k in ("aexp", "omega_m", "omega_l", "omega_k")), order)
        rules[order] = dict(scale_ratio=nodes.tolist(), weights=w.tolist())
        total = np.zeros_like(static)
        for x, weight in zip(nodes, w, strict=True):
            total += weight*sample(x)
        predictions[f"fixed_contrast_{order}"] = total
    predictions["constant_physical_force"] = w.sum()*static
    result = dict(header=info, elapsed_myr=c["elapsed_myr"], quadrature=rules,
                  max_poisson_residual=max(errors), contrasts={})
    for i, (name, actual) in enumerate(measured.items()):
        rows = {}
        for label, pair in predictions.items():
            value = pair[i]
            rows[label] = dict(target=value[0], target_fractional_error=value[0]/actual[0]-1.,
                               matched={k: score(actual, value, m) for k, m in masks.items()})
        ref = rows["quadratic"]["matched"]["0.05"]
        old = base["conditional"]["0.05"] if i == 0 else field["matched"]["0.05"]
        np.testing.assert_allclose(ref["raw_rms_ratio"], old["rms_over_actual_rms" if i == 0 else "raw_rms_ratio"],
                                   rtol=1.e-7, atol=0.)
        diff = predictions["fixed_contrast_8"][i]-predictions["fixed_contrast_4"][i]
        result["contrasts"][name] = dict(target_measured=actual[0], predictions=rows,
            quadrature_delta_target=diff[0], quadrature_rms_over_actual_rms={
                k: np.linalg.norm(diff[m])/np.linalg.norm(actual[m]) for k, m in masks.items()})
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with set_workers(int(os.environ["SLURM_CPUS_PER_TASK"])):
        data = evaluate(*map(Path, sys.argv[1:]))
    Path("result.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
