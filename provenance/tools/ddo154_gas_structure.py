"""DDO 154. Remove structure in the atomic gas while fixing deposited mass and mean radius."""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path

import numpy as np

from analyze_qumond_spherical_reference import UNITS_TIME_S
from ngc2403_fr02_periodic_boxes import disc_source, solve_disc

# Reconstruct all three statistics with their original covariance and ring order.
stream = io.StringIO()
with redirect_stdout(stream):
    import ddo154_acceleration as base
assert json.loads(stream.getvalue()) == json.loads(Path("expected.json").read_text())

stars = np.loadtxt("star_profile_code.dat", skiprows=1)
gas = np.loadtxt("hi_profile_code.dat", skiprows=1)
source = json.loads(Path("source_contract.json").read_text())
assert source["distance_mpc"] == 4.04 and source["stellar_mass_to_light"] == .5
assert gas.shape == (53, 2) and gas[-1, 1] == 0 and np.all(np.diff(gas[:, 0]) > 0)
sigma = gas[:-1:2, 1]
np.testing.assert_array_equal(sigma, gas[1::2, 1])
conversion = source["gas_helium_factor"] * source["surface_density_to_code_per_msun_pc2"]
np.testing.assert_allclose(sigma, base.table[:, 10]*conversion, rtol=1e-11)
angles = base.table[:, 0]
np.testing.assert_array_equal(angles, 15*np.arange(1, 27))
I = np.eye(len(sigma))
D = np.diff(I, n=2, axis=0)
free = I[:, 2:-2]  # Keep both terminal pairs and the outer taper fixed.


def moments(n, dx):
    # Compute weights through the exact same linear interpolation as the Poisson source.
    x = (np.arange(n)+.5)*dx
    radius = np.hypot(x[:, None], x[None, :])
    radius = radius[radius < gas[-1, 0]]
    assert gas[-1, 0] <= source["gas_taper_start_code"] + 1e-14
    W = []
    for row in I:
        value = np.interp(radius, gas[:, 0], np.r_[row.repeat(2), 0])
        W.append([value.sum(), value @ (64*radius)])
    return np.array(W).T * 4*dx**2


def smooth(s, W, strength):
    # Minimize ||s'-s||² + strength ||D s'||², subject to the two constraints.
    A = D @ free
    B = (W @ free) / np.linalg.norm(W @ free, axis=1)[:, None]
    system = np.block([[np.eye(A.shape[1])+strength*A.T@A, B.T],
                       [B, np.zeros((2, 2))]])
    coef = np.linalg.solve(system, np.r_[-strength*A.T@(D@s), 0, 0])
    result = s+free@coef[:-2]
    assert result.min() > 0
    np.testing.assert_allclose(W@result, W@s, rtol=2e-14, atol=0)
    np.testing.assert_array_equal(result[[0,1,-2,-1]], s[[0,1,-2,-1]])
    return result


def field(s, contract, n, dx):
    trial = gas.copy()
    trial[:-1, 1] = s.repeat(2)
    masses, b, q = solve_disc(stars, trial, contract, .5, n, base.r, UNITS_TIME_S, 4, dx=dx)
    return np.array(masses), np.square([b, q])*base.scale


def run():
    inputs, fields, responses = [], [], []
    changes = {}
    for box, mesh in base.grids:
        n, dx = mesh//2, box/(64.*mesh)
        W = moments(n, dx)
        np.testing.assert_allclose(smooth(1+angles/400., W, 16), 1+angles/400., atol=2e-14, rtol=0)
        np.testing.assert_array_equal(smooth(sigma, W, 0), sigma)
        for h in base.heights:
            contract = dict(source, gas_exp_scaleheight_code=h/64)
            _, orig = disc_source(stars, gas, contract, .5, n, dx=dx)
            reference = base.A[h, (box, mesh)]
            if (box, mesh) == (64, 512):
                _, check = field(sigma, contract, n, dx)
                np.testing.assert_allclose(check, reference, rtol=1e-10)
            for strength in (1, 16):
                print(box, mesh, h, strength, flush=True)
                sm = smooth(sigma, W, strength)
                assert base.norm(D@sm) < base.norm(D@sigma)
                moved = float(W[0]@abs(sm-sigma)/(2*(W[0]@sigma)))
                if h == .2:
                    for a, gas0, gas1 in zip(angles, sigma, sm, strict=True):
                        inputs.append(dict(box=box, mesh=mesh, strength=strength, arcsec=a,
                                           original_HI_msun_pc2=gas0/conversion,
                                           smoothed_HI_msun_pc2=gas1/conversion, mass_moved=moved))
                mass, trial = field(sm, contract, n, dx)
                np.testing.assert_allclose(mass, orig, rtol=5e-14, atol=0)
                db, dq = reference-trial
                args = dict(height=h, box=box, mesh=mesh, strength=strength)
                for a, b, q, x, y in zip(base.angles, *reference, db, dq, strict=True):
                    fields.append(dict(**args, arcsec=a, baryon=b, qumond=q,
                                       delta_b=x, delta_q=y, delta_gap=y-x))
                for (profile, corr, design), (_, T, _) in base.measurements.items():
                    if profile != "circular":
                        continue
                    change = T@(dq-db)
                    changes[h, strength, corr, design, box, mesh] = change
                    for (anchor, offset, c), dark in base.dark.items():
                        full = T@(reference[1]-reference[0]-dark)
                        reduced = T@(trial[1]-trial[0]-dark)
                        np.testing.assert_allclose(full-reduced, change, atol=2e-12, rtol=0)
                        responses.append(dict(**args, corr=corr, design=design,
                            anchor=anchor, stellar=offset, concentration=c,
                            full=base.norm(full), smoothed=base.norm(reduced),
                            response=base.norm(change), baryon=base.norm(T@db), qumond=base.norm(T@dq),
                            projection=(full@change)/(full@full),
                            fractional_drop=1-(reduced@reduced)/(full@full)))
    for path, rows in zip(["source", "fields", "responses"], [inputs, fields, responses], strict=True):
        base.write_csv(path+".csv", rows)
    assert len(responses) == 1728
    report = []
    for strength in (1, 16):
        for corr in ("diagonal", "exponential_1kpc"):
            for design in base.designs:
                sub = [p for p in responses if p["box"]==64 and p["mesh"]==1024
                       and (p["strength"],p["corr"],p["design"])==(strength,corr,design)]
                assert len(sub) == 36
                row = {k:base.span([p[k] for p in sub]) for k in
                       ("full","smoothed","response","baryon","qumond","projection","fractional_drop")}
                for name, i, j in (("mesh_change",1,2), ("box_change",1,3)):
                    row[name] = max(base.norm(changes[h,strength,corr,design,*base.grids[i]]
                                              -changes[h,strength,corr,design,*base.grids[j]])
                                    for h in base.heights)
                row["mass_moved"] = base.span([p["mass_moved"] for p in inputs if p["strength"]==strength])
                report.append(dict(strength=strength, corr=corr, design=design, **row))
    Path("summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print("DDO154_GAS_STRUCTURE_VERIFIED")


if __name__=="__main__":
    run()
