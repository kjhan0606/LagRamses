"""Cross-check the native solver with lagCAMB and a separate time integrator on Grammar."""
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bimond_shared_dust import SharedDust
from chart_cells import geometry
from test_shared_native import bind

mp.mp.dps = 45
native, cells = bind(Path("shared.so").resolve())
mesh = 12


def reference(model, a0, a1, y, box):
    """Integrate in a. Differentiate lagCAMB's chart velocity along the endpoint tangent."""
    model.check_interval(a0, a1)

    def rhs(a, state):
        rates, _ = model.evaluate(a, state)
        return np.array(rates, float)/float(a*model.background(a)[1])

    sol = solve_ivp(rhs, (a0, a1), y, method="DOP853", rtol=5.e-14, atol=1.e-16)
    assert sol.success and sol.t[-1] == a1
    final = sol.y[:, -1]
    a = mp.mpf(a1)
    state = tuple(map(mp.mpf, final))
    rates, _ = model.evaluate(a, state)
    da = a*model.background(a)[1]
    chart = model.ordinary_volume_chart(a, [state])
    rows = []
    for sector in ("ordinary", "twin"):
        def drift(t):
            column = [v + t*r for v, r in zip(state, rates)]
            epoch = a + t*da
            data = model.ordinary_volume_chart(epoch, [column])
            return epoch**2*data[sector+"_dz_dtau"][0]/box

        rows.append([-chart[sector+"_count"][0]/(model.k*box), drift(0), a*a*mp.diff(drift, 0)])
    return final, np.array(rows, float)


def relative(actual, expected):
    return float(np.max(abs(actual-expected))/np.max(abs(expected)))


def check_grid(mode, actual, expected):
    indices = np.indices((mesh,)*3, dtype=np.int32)[::-1].reshape(3, -1).T.copy()
    out = np.empty((len(indices), 2, 10))
    assert cells(mesh, len(indices), 1, indices, mode, np.zeros(1), actual, out) == 0
    density, faces = geometry(mode, mesh)
    wave = 2*np.pi*np.linalg.norm(mode)
    target = np.empty_like(out)
    target[:, :, 0] = -wave*density.reshape(-1, 1)*expected[:, 0]
    for j in range(3):
        target[:, :, 1+3*j:4+3*j] = faces.reshape(-1, 1, 3)*expected[None, :, j, None]
    return [relative(out[:, :, s], target[:, :, s]) for s in (0, slice(1, 4), slice(4, 7), slice(7, 10))]


def check_case(name, mass, vac, box, m, a0, a1):
    mode = np.array(m, np.int32)
    k = 2*mp.pi*mp.sqrt(sum(x*x for x in m))/box
    model = SharedDust(mass, vac, k)
    rows = []
    for i, initial in enumerate(np.eye(4)):
        answer, expected = reference(model, a0, a1, initial, box)
        history = []
        for n in (64, 128, 256, 512):
            state, amp = initial.copy(), np.empty((2, 3))
            assert native(a0, a1, mass, vac, box, mesh, mode, n, state, amp) == 0
            errors = [relative(state, answer)]
            errors.extend(relative(amp[:, j], expected[:, j]) for j in range(3))
            history.append(errors)
        grid = check_grid(mode, amp, expected)
        # Start a second interval from the returned canonical state, never from the reference.
        middle = np.sqrt(a0*a1)
        saved = initial.copy()
        partial = np.empty_like(amp)
        for left, right in ((a0, middle), (middle, a1)):
            assert native(left, right, mass, vac, box, mesh, mode, 256, saved, partial) == 0
        split = max([relative(saved, state)] + [relative(partial[:, j], amp[:, j]) for j in range(3)])
        assert split < 2.e-11 and max(grid+history[-1]) < 2.e-9, (name, i, split, grid, history)
        rows.append(dict(column=i, errors=history, grid=grid, split=split,
                         state=state.tolist(), amplitudes=amp.tolist()))
    worst = np.max([row["errors"] for row in rows], axis=(0, 2))
    order = np.log2(worst[0]/worst[1])
    assert order > 3.5, (name, worst)
    return dict(case=name, mass=mass, vacuum=vac, box=box, mode=m, a=[a0, a1],
                steps=[64, 128, 256, 512], initial_order=float(order), columns=rows)


if __name__ == "__main__":
    results = [
        check_case("matter", 3., 0., 3., [1, -2, 1], .7, 1.),
        check_case("through_zero_mobility", 1., .5, 4., [-2, 1, 1], .88, 1.05),
        check_case("after_pole_local_only", 1., 1., 2., [1, 1, 1], 1., 1.25),
        check_case("G451_box_scale_only", 3*.0493017, 0., 2500/299792.458, [1, 0, 0], .01, .01005),
    ]
    print(json.dumps(results, indent=2, allow_nan=False))
