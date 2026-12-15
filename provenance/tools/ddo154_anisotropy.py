"""Sharp marginal constraints on sigma_R / sigma_z at fixed observed intervals."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


class Profile:
    """Fit all rings and both windows for every individual endpoint."""

    def __init__(self, mass, pressure, baryons, edges, basis, rows, inclination):
        self.m, self.p, self.edges, self.basis, rows = map(
            lambda x: np.asarray(x, float), (mass, pressure, edges, basis, rows))
        self.g, self.z = map(np.asarray, baryons)
        n = self.n = len(self.g)
        if (not n or not 0 < inclination < 90 or self.m.ndim != 2 or not len(self.m)
                or self.m.shape[1] != n or self.m.shape != self.p.shape or np.any(self.m < 0)
                or self.edges.ndim != 1 or not len(self.edges) or min(self.edges) <= 0
                or np.any(np.diff(self.edges) <= 0) or self.basis.shape != (2*n, len(self.edges))
                or np.any(self.basis <= 0) or rows.ndim != 2 or rows.shape[0] != n or rows.shape[1] < 10
                or self.g.shape != (n,) or self.z.shape != (n,) or min(self.z) <= 0 or min(self.g) <= 0
                or not all(np.isfinite(x).all() for x in
                           (self.m, self.p, self.g, self.z, self.edges, self.basis, rows))):
            raise ValueError("Invalid moment problem")
        np.testing.assert_allclose(self.m.sum(axis=1), 1., atol=1.e-12, rtol=0.)
        self.s = np.sin(np.deg2rad(inclination))**2
        self.c = np.cos(np.deg2rad(inclination))**2
        v, ev, d, ed = rows[:, [2, 3, 8, 9]].T
        speed, error = np.r_[v, d], np.r_[ev, ed]
        if np.any(speed <= error) or min(error) <= 0:
            raise ValueError("Invalid observation")
        self.low, self.high = (speed-error)**2, (speed+error)**2
        offset = np.r_[np.zeros(n), self.c*self.z]
        self.lo, self.hi = self.low-offset, self.high-offset
        self.norm = self.basis.max(axis=0)
        self.a, self.b = np.split(self.basis/self.norm, 2)
        self.rhs = self.m@self.g

    def floor(self, j, sign, eta, beta):
        # The target is sign*u_j/Z_j. Its lower bound follows by eliminating
        # the rotation, in-plane variance, and all nonnegative ball weights.
        unit = np.eye(self.n)[j]*sign
        ma, pa = eta@self.m, eta@self.p
        bx, bw = np.split(beta, 2)
        bx = np.maximum(bx, ma)
        bw = np.maximum(bw, (pa-unit)/self.s)
        beta = np.r_[bx, bw]
        support = np.maximum(beta, 0.)@self.hi + np.minimum(beta, 0.)@self.lo
        offset = (eta@self.rhs-support)/self.z[j]
        halo = (ma@self.a + self.c*(bw@self.b))/self.b[j]
        lower = min(offset, halo.min())
        return float(lower), beta, halo

    def endpoint(self, j, sign, seed):
        # Divide the nonnegative physical variables x,u,h and 1 by Z_j.
        # Multiplying through by Z_j restores all the original constraints.
        n = self.n
        if sign not in (1, -1) or j not in range(n):
            raise ValueError("Invalid endpoint")
        unit = np.eye(n)
        used = np.unique(seed)
        for iteration in range(9):
            if iteration == 8:
                used = np.arange(len(self.edges))
            a, b = self.a[:, used], self.b[:, used]
            eq = np.column_stack((self.m, self.p, -self.m@a, -self.rhs))
            norm = np.r_[np.zeros(2*n), b[j], self.z[j]]
            obs = np.block([[unit, np.zeros_like(unit), np.zeros_like(b)],
                            [np.zeros_like(unit), self.s*unit, self.c*b]])
            inequalities = np.column_stack((np.vstack((obs, -obs)), np.r_[-self.hi, self.lo]))
            objective = np.zeros(len(norm))
            objective[n+j] = sign
            fit = linprog(objective, A_ub=inequalities, b_ub=np.zeros(4*n),
                          A_eq=np.vstack((eq, norm)), b_eq=np.r_[np.zeros(len(eq)), 1.],
                          method="highs", options={"primal_feasibility_tolerance": 1.e-9,
                                                   "dual_feasibility_tolerance": 1.e-9})
            if fit.status == 2 and len(used) < len(self.edges):
                used = np.arange(len(self.edges))
                continue
            if not fit.success or fit.x[-1] <= 0:
                raise ArithmeticError(f"Ring {j}, direction {sign}: {fit.message}")
            eta = fit.eqlin.marginals[:-1]
            high, low = np.split(fit.ineqlin.marginals, 2)
            lower, beta, limits = self.floor(j, sign, eta, low-high)
            if fit.fun-lower <= 1.e-6:
                break
            # Add the most restrictive omitted balls from each radial interval.
            bad = [part[limits[part].argmin()] for part in np.array_split(
                np.arange(len(limits)), min(64, len(limits)))]
            used = np.union1d(used, bad)
        else:
            raise ArithmeticError(f"Unresolved full halo bound at {j}: {lower}, {fit.fun}")
        x = np.maximum(fit.x[:-1]/fit.x[-1], 0.)
        active = x[2*n:] > 0.
        indices = used[active]
        coeff = x[2*n:][active]/self.norm[indices]
        return dict(signed_lower=lower, signed_attained=float(sign*x[n+j]/(
                        self.z[j]+self.basis[n+j, indices]@coeff)),
                    eta=eta.tolist(), beta=beta.tolist(), rotation2=x[:n].tolist(),
                    radial_variance=x[n:2*n].tolist(), ball_indices=indices.tolist(),
                    ball_coefficients=coeff.tolist(), columns=len(used))

    def check(self, j, sign, result):
        # Independently reconstruct each fit and check the dual in physical units.
        ids = np.asarray(result["ball_indices"])
        if ids.size and ids.dtype.kind not in "iu":
            raise ValueError("Non-integer sphere index")
        ids = ids.astype(int)
        coeff, x, u, eta, beta = (np.asarray(result[k], float) for k in
            ("ball_coefficients", "rotation2", "radial_variance", "eta", "beta"))
        bound = result["signed_lower"]
        if (ids.ndim != 1 or coeff.shape != ids.shape or np.any(ids < 0)
                or np.any(ids >= len(self.edges)) or np.any(np.diff(ids) <= 0)
                or x.shape != (self.n,) or u.shape != x.shape or eta.shape != (len(self.m),)
                or beta.shape != (2*self.n,) or np.any(coeff <= 0) or min(x) < 0 or min(u) < 0
                or not np.isfinite(np.r_[coeff, x, u, eta, beta, bound, result["signed_attained"]]).all()):
            raise ValueError("Invalid saved profile")
        g, z = np.split(np.r_[self.g, self.z]+self.basis[:, ids]@coeff, 2)
        residual = np.max(abs(self.m@(x-g)+self.p@u))
        predicted = np.r_[x, self.s*u+self.c*z]
        excess = max(0., np.max(self.low-predicted), np.max(predicted-self.high))
        actual = sign*u[j]/z[j]
        if (residual > 1.e-6 or excess > 1.e-6 or abs(actual-result["signed_attained"]) > 1.e-8
                or actual < bound-1.e-8 or actual-bound > 1.1e-6):
            raise ArithmeticError("Kinematic witness or precision failed")
        bx, bw = np.split(beta, 2)
        radial, pressure = eta@self.m, eta@self.p
        vertical = self.c*bw-bound*np.eye(self.n)[j]
        support = beta@np.where(beta > 0., self.high, self.low)
        if (np.any(bx < radial-1.e-11)
                or np.any(self.s*bw+sign*np.eye(self.n)[j] < pressure-1.e-11)
                or np.any(np.r_[radial, vertical]@self.basis < -1.e-11*self.norm)
                or radial@self.g+vertical@self.z < support-1.e-8):
            raise ArithmeticError("Invalid full spherical lower bound")
        return float(residual), float(excess)

    def profile(self, reference):
        seed = np.unique(np.r_[np.linspace(0, len(self.edges)-1, min(128, len(self.edges)), dtype=int),
                              np.searchsorted(self.edges, reference["ball_radii_kpc"])])
        records = []
        for j, prev in enumerate(reference["radial_over_vertical_variance"]):
            pair = {}
            for name, sign in (("minimum", 1), ("maximum", -1)):
                fit = self.endpoint(j, sign, seed)
                seed = np.union1d(seed, np.asarray(fit["ball_indices"], int))
                pair[name] = fit
            lo = max(0., pair["minimum"]["signed_lower"])
            hi = -pair["maximum"]["signed_lower"]
            if not lo-1.e-7 <= prev <= hi+1.e-7 or hi < lo:
                raise ArithmeticError("Lost the feasible archived profile")
            records.append(pair)
        return records


def analyze():
    from ddo154_balance import kernels
    from ddo154_column import sphere_basis
    from ddo154_observed_sphere import replay
    from ddo154_vertical import GRIDS, quadrature, verify_balance

    inputs = Path("inputs")
    report = json.loads((inputs/"vertical.json").read_text())
    saved = json.loads((inputs/"observed_sphere.json").read_text())
    table = np.loadtxt(inputs/"iorio.txt")
    gas = np.loadtxt(inputs/"hi_profile_code.dat", skiprows=1)
    verify_balance(report, table, GRIDS)
    scale = 4040*np.pi/648000
    rows = table[3:24]
    r = scale*rows[:, 0]
    np.testing.assert_array_equal(r, saved["radius_kpc"])
    np.testing.assert_array_equal(rows[:, 0], np.arange(60, 361, 15))
    ops = [kernels(r, gas*[64., 1.], r[4:17:2], w*scale) for w in (30, 60)]
    mass, pressure = (np.vstack(t) for t in zip(*ops))
    records, results = [], []
    for case, old in zip(report["settings"], saved["settings"], strict=True):
        keys = ("height_kpc", "box_kpc", "mesh")
        tag = {k: case[k] for k in keys}
        if tag != {k: old[k] for k in keys} or old["inclination_deg"] != 67.9:
            raise ValueError("Profile geometry mismatch")
        moments = case["balance"]["baryons"]
        baryons = [moments[k] for k in ("gravity_v2", "required_dispersion2")]
        edges, basis = sphere_basis(r, *quadrature(case["height_kpc"], case["cell_kpc"]))
        if old["ball_count"] != len(edges) or old["variable_ratio"]["upper"] >= 1.:
            raise ValueError("Missing feasible reference")
        replay(old, mass, pressure, baryons, edges, basis, rows)
        model = Profile(mass, pressure, baryons, edges, basis, rows, old["inclination_deg"])
        pairs = json.loads(json.dumps(model.profile(old["variable_ratio"]), allow_nan=False))
        if len(pairs) != len(r):
            raise ValueError("Missing profile")
        for j, pair in enumerate(pairs):
            small, large = pair["minimum"], pair["maximum"]
            stats = [model.check(j, 1, small), model.check(j, -1, large)]
            lo, hi = max(0., small["signed_lower"]), -large["signed_lower"]
            records.append(dict(**tag, angle_arcsec=rows[j, 0], radius_kpc=r[j],
                sigma_ratio_lower=np.sqrt(lo), sigma_ratio_upper=np.sqrt(hi),
                variance_ratio_lower=lo, variance_ratio_upper=hi,
                feasible_low=small["signed_attained"], feasible_high=-large["signed_attained"],
                max_residual_v2=max(x[0] for x in stats), max_excess_v2=max(x[1] for x in stats),
                max_variance_gap=max(small["signed_attained"]-lo, hi+large["signed_attained"])))
        results.append(dict(**tag, ball_count=len(edges), profiles=pairs))
        print("Checked", tag, len(pairs)*2, "profiles", flush=True)
    if len(records) != 168:
        raise ValueError("Incomplete height and resolution coverage")
    with open("profiles.json", "x") as stream:
        json.dump(dict(parent_job=1751317, angle_arcsec=rows[:, 0].tolist(), settings=results),
                  stream, allow_nan=False, separators=(",", ":"))
    with open("bounds.csv", "x") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    with open("envelopes.csv", "x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["height_kpc", "angle_arcsec", "min_sigma_ratio", "max_sigma_ratio"])
        for h in (.2, .65):
            for theta in rows[:, 0]:
                subset = [v for v in records if v["height_kpc"] == h and v["angle_arcsec"] == theta]
                if len(subset) != 4:
                    raise ValueError("Incomplete grid envelope")
                writer.writerow([h, theta, min(v["sigma_ratio_lower"] for v in subset),
                                 max(v["sigma_ratio_upper"] for v in subset)])
    for key in ("max_variance_gap", "max_residual_v2", "max_excess_v2"):
        print(key, max(v[key] for v in records))


if __name__ == "__main__":
    analyze()
