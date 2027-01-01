"""Compare the change of the G451 tagged gas spin vector with gravitational torque."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

import g451_paired_force as gravity

EPOCHS = ("epoch", "resume", "extend", "step621")
close = np.testing.assert_allclose


def axial(m):
    """Sum of x cross y from the matrix sum of x_i y_j."""
    return np.array([m[1, 2]-m[2, 1], m[2, 0]-m[0, 2], m[0, 1]-m[1, 0]])


class Torque:
    def __init__(self, model):
        self.model = model
        self.raw = np.zeros((10, 10))
        self.fields = {}
        self.cells = 0

    def accumulate(self, x, u, g, w):
        values = np.column_stack((np.ones(len(w)), x, u, g))
        self.raw += (values.T*w) @ values
        self.cells += len(w)

    def leaves(self, f, key, sl, idx, x, w, rho):
        u = np.column_stack([f["hydro"][key][f"uold_{i}"][sl][idx] for i in (2, 3, 4)])
        g = np.zeros_like(u)
        if self.model == "q":
            g = np.column_stack([f["gravity"][key][f"f_{i}"][sl][idx] for i in (1, 2, 3)])
        self.accumulate(x, u/rho[:, None], g, w)

    def field(self, size, name, offsets, forces):
        # Each offset is the mass-weighted first moment, not the force cell centre.
        self.fields[f"{size}_{name}"] = axial(offsets.T @ forces)

    def centred(self):
        if not (self.raw[0, 0] > 0 and np.isfinite(self.raw).all()):
            raise ValueError("Invalid tracer moments")
        m = self.raw / self.raw[0, 0]
        cov = m[1:, 1:] - np.outer(m[0, 1:], m[0, 1:])
        return m[0, 1:4], m[0, 4:7], cov[:3, 3:6], cov[:3, 6:9]


def sample(path, fit, native, reference):
    m = fit["model"]
    gas = fit["all_tag"]
    if (fit["status"] != "gas" or gas["negative_mass_fraction"] > 1.e-12
            or gas["outside_fraction"] > 1.e-12):
        raise ValueError("The conserved tracer must be localized in the periodic box")
    obs = Torque(m)
    prior = dict(aexp=fit["aexp"], all_tag=dict(gas, offset_kpc=gas["centre_kpc"]))
    row = gravity.sample(path, m, prior, native, observer=obs)
    if reference is not None:
        for size in ("128", "256"):
            for name, expected in reference[size].items():
                if name != "max_residual":
                    close(row[size][name], expected, rtol=1.e-8, atol=1.e-12)
    a = row["a"]
    info = gravity.read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    # The shear measurements use the nominal box length for proper distances.
    length = 25000*a/(info["H0"]/100)
    velocity = 2500/a
    h = row["H_code"]
    close(h*velocity/length, fit["H_kms_kpc"], rtol=1.e-10, atol=0)
    x, u, xu, xg = obs.centred()
    if obs.cells != gas["cells"]:
        raise ValueError("The spin and torque measurements use different leaves")
    close(obs.raw[0, 0], gas["mass"], rtol=1.e-10, atol=0)
    close(x*length, gas["centre_kpc"], rtol=1.e-9, atol=1.e-10)
    close(u*velocity, gas["bulk_kms"], rtol=1.e-9, atol=1.e-10)
    angular = axial(xu)*length*velocity
    close(angular, gas["j_xyz"], rtol=1.e-8, atol=1.e-9)
    if m == "q":
        close(-np.trace(xg)/(row["r2"]*h*h), row["native"], rtol=1.e-8, atol=1.e-11)
        obs.fields["native_q"] = axial(xg)
    for n in (128, 256):
        if m == "l":
            close(obs.fields[f"{n}_total"], obs.fields[f"{n}_cdm"]+obs.fields[f"{n}_gas_newton"],
                  rtol=1.e-8, atol=1.e-16)
        else:
            obs.fields[f"{n}_extra"] = obs.fields[f"{n}_total"]-obs.fields[f"{n}_gas_newton"]
    # a^2 H/H0 is the derivative of ln(a) with respect to supercomoving time.
    # The factor L_phys*V_unit is constant, hence no Hubble torque.
    rates = {k:(v*length*velocity/h).tolist() for k, v in obs.fields.items()}
    return dict(epoch=fit["epoch"], model=m, a=a, z=row["z"], step=row["step"],
                tracer_mass=obs.raw[0, 0], j=angular.tolist(), dj_dln_a_gravity=rates,
                projections=row)


def budget(rows):
    if len(rows) < 2 or len({r["model"] for r in rows}) != 1:
        raise ValueError("Need consecutive outputs of one model")
    x = np.log([r["a"] for r in rows])
    if not np.all(np.isfinite(x)) or not np.all(np.diff(x) > 0):
        raise ValueError("Non-increasing expansion factors")
    change = np.subtract(rows[-1]["j"], rows[0]["j"])
    size = np.linalg.norm(change)
    if not size > 0:
        raise ValueError("The direction of angular momentum change is undefined")
    result = dict(first=rows[0]["epoch"], last=rows[-1]["epoch"], delta_j=change.tolist(),
                  norm_delta_j=size, fields={})
    for key in rows[0]["dj_dln_a_gravity"]:
        rates = np.array([r["dj_dln_a_gravity"][key] for r in rows])
        pred = np.diff(x) @ ((rates[:-1]+rates[1:])/2)
        norm = np.linalg.norm(pred)
        item = dict(integral=pred.tolist(), projected_fraction=pred@change/size**2,
                    relative_vector_residual=np.linalg.norm(pred-change)/size,
                    direction_cosine=float(np.clip(pred@change/(norm*size), -1, 1)) if norm else None)
        if len(rows) > 2:
            alt = simpson(rates, x=x, axis=0)
            item.update(simpson=alt.tolist(), quadrature_difference_over_change=np.linalg.norm(alt-pred)/size)
        result["fields"][key] = item
    return result


def run():
    early = gravity.read("early.json")
    late = gravity.read("late.json")
    old = gravity.read("paired.json")
    native = gravity.read("moments.json")["qumond"]
    fits = {(r["epoch"], r["model"]):r for r in early if r["epoch"] in EPOCHS[:3]}
    fits.update({(r["epoch"], r["model"]):r for r in late})
    snapshots = [line.split() for line in Path("snapshots.txt").read_text().splitlines()]
    if [r[0] for r in snapshots] != list(EPOCHS):
        raise ValueError("Unexpected snapshot sequence")
    outputs = {"l":[], "q":[]}
    for i, (epoch, left, right) in enumerate(snapshots):
        for m, src in (("l", left), ("q", right)):
            ref = None if epoch == "step621" else old[epoch][m]
            row = sample(Path(src), fits[epoch, m], native[i], ref)
            outputs[m].append(row)
        close(outputs["l"][-1]["a"], outputs["q"][-1]["a"], rtol=1.e-11, atol=0)
    intervals = {}
    for m, series in outputs.items():
        close([r["tracer_mass"] for r in series], series[0]["tracer_mass"], rtol=1.e-9, atol=0)
        intervals[m] = [budget(series[i:i+2]) for i in range(len(series)-1)] + [budget(series)]
    report = dict(units="proper kpc km/s for j, its changes, and derivatives per ln(a)",
                  scope="Full padded tracer. Gravity only. Residuals include pressure, mesh, transport and time sampling.",
                  outputs=outputs, intervals=intervals)
    Path("torque.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    run()
