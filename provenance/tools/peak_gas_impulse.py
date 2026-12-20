"""Eulerian peculiar velocity changes on fixed comoving L14 cells."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

EPOCHS = (.01007596192292711, .011699877790578905, .01387312356273937)
WIDTH = 84  # two stencil layers outside the sphere of radius 40 cells
DX = 2.**-14


def core(x):
    return x[..., 2:-2, 2:-2, 2:-2]


def grad(x, axis, order, dx):
    y = np.moveaxis(x, axis, 0)
    def diff(j):
        return y[2+j:len(y)-2+j, 2:-2, 2:-2] - y[2-j:len(y)-2-j, 2:-2, 2:-2]
    assert order in (2, 4)
    derivative = diff(1)/2 if order == 2 else (8*diff(1)-diff(2))/12
    return np.moveaxis(derivative/dx, 0, axis)


def hydro(rho, v, pressure, order, dx):
    adv = np.array([-sum(core(v[j])*grad(u, j, order, dx) for j in range(3)) for u in v])
    p = np.array([-grad(pressure, j, order, dx)/core(rho) for j in range(3)])
    return adv, p


def read(name, centre, index, *, primitives=False):
    branch = name[0]
    number = 2 if index == 1 and (branch == "q" or Path(name, "output_00002").is_dir()) else 1
    if index == 2:
        number = {'q': 3, 'n': 2, 'l': 1}[branch]
        if branch == "q" and Path("q_route.json").is_file():
            from peak_q320_route import routed_number
            number = routed_number(Path(name))
    sub = Path(name, f"output_{number:05d}")
    path = sub/f"data_{number:05d}.h5"
    info = dict(tuple(t.strip() for t in line.split("=")) for line in
                (sub/f"info_{number:05d}.txt").read_text().splitlines() if line.count("=") == 1)
    cfg = dict(tuple(t.strip().lower() for t in line.split("!")[0].split("=")) for line in
               Path(name, "effective.nml").read_text().splitlines() if line.split("!")[0].count("=") == 1)
    assert cfg["use_mond"] == (".true." if branch == "q" else ".false.")
    gamma = float(cfg["gamma"].replace("d", "e"))
    np.testing.assert_allclose(gamma, 5/3, rtol=1.e-12)
    buf = np.full((8, WIDTH, WIDTH, WIDTH), np.nan)
    with h5py.File(path) as f:
        attr = lambda k: f["header"].attrs[k].item()
        a, om = attr("aexp"), attr("omega_m")
        np.testing.assert_allclose(a, EPOCHS[index], rtol=1.e-11)
        np.testing.assert_allclose([om, attr("omega_b"), attr("h0"), attr("boxlen_ini")],
                                   [.315 if branch == "l" else .0493017, .0493017, 67.36, 100.], rtol=1.e-6)
        step = int(info["nstep_coarse"])
        assert attr("nstep_coarse") == step
        if branch != "l":
            assert step == (8,160,320)[index] == attr("qumond_source_generation")
        units = physical_units(path, a, attr("boxlen_ini"), attr("h0"), om)
        vunit = units.box_kpc*M_PER_KPC/units.time_seconds
        grid, gas, gravity = [f[k+"/level_14"] for k in ("amr","hydro","gravity")]
        parent = grid_parent_coordinates(np.column_stack([grid[f"xg_{i}"][:] for i in (1,2,3)]),14)
        for offset in range(0, len(parent), 65536):
            sl = slice(offset*8, (offset+65536)*8)
            ids = np.flatnonzero(grid["son_flag"][sl] == 0)
            pos = 2*parent[offset+ids//8]+CHILD_BITS[ids%8]-centre+WIDTH//2
            keep = np.all((pos >= 0) & (pos < WIDTH), axis=1)
            if not keep.any():
                continue
            idx, ijk = ids[keep], tuple(pos[keep].T)
            assert np.unique(np.ravel_multi_index(ijk, buf.shape[1:])).size == len(idx)
            assert np.isnan(buf[0][ijk]).all()
            for i in range(5):
                buf[i][ijk] = gas[f"uold_{i+1}"][sl][idx]
            assert (gas["uold_18" if branch == "l" else "uold_19"][sl][idx] > .5*buf[0][ijk]).all()
            for i in range(3):
                buf[5+i][ijk] = gravity[f"f_{i+1}"][sl][idx]
    assert np.isfinite(buf).all() and buf[0].min() > 0
    rho = buf[0]
    v = buf[1:4]/rho
    pressure = (gamma-1)*(buf[4]-.5*rho*np.sum(v*v, axis=0))
    assert pressure.min() > 0
    if primitives:
        # Include the two-cell margin for conservative flux derivatives.
        result = (rho, v, buf[5:8], pressure)
    else:
        result = dict(velocity=core(v), gravity=core(buf[5:8]))
        for order in (2, 4):
            result[f"adv{order}"], result[f"p{order}"] = hydro(rho,v,pressure,order,DX)
    density = [float(info[k]) for k in ("omega_m","omega_l","omega_k")]
    np.testing.assert_allclose(sum(density), 1., atol=1.e-10, rtol=0)
    return result, dict(step=step, a=a, omega=density, time=float(info["time"]), vunit_ms=vunit,
                        dx_kpc=units.box_kpc*DX, file=str(path.resolve()))


def physical_weights(a0, a1, omega):
    """Weights for a gravitational acceleration linear in a in physical units."""
    # d tau / da from patch/cuRamses/init_time.f90 with Lambda and curvature.
    # At fixed physical force, the code acceleration varies as a^3.
    om, ol, ok = omega
    nodes, weights = np.polynomial.legendre.leggauss(16)
    fraction = .5*(nodes+1.)
    a = a0 + (a1-a0)*fraction
    w = .5*(a1-a0)*weights/np.sqrt(a**3*(om+ok*a+ol*a**3))
    return w.sum(), np.array([w@((1-fraction)*(a/a0)**3), w@(fraction*(a/a1)**3)])


def integrate(x, y, dt, unit, weights):
    # In supercomoving code time, du/dtau = f - (u.grad)u - grad(P)/rho.
    # Convert both endpoints using the FINAL velocity unit to include Hubble drag.
    assert dt > 0 and unit > 0
    out = {k: .5*dt*unit*(x[k]+y[k]) for k in x if k != "velocity"}
    out["physical_g"] = unit*(weights[0]*x["gravity"]+weights[1]*y["gravity"])
    out["start"] = x["velocity"]*unit
    out["end"] = y["velocity"]*unit
    out["change"] = out["end"]-out["start"]
    out["half_swing"] = .5*dt*unit*(y["gravity"]-x["gravity"])
    return out


def project(data, mask, basis):
    # The 40-cell sphere has 268096 samples. Rounding of three independent
    # bulk projections can otherwise exceed the local velocity tolerance.
    if np.finfo(np.longdouble).nmant <= np.finfo(float).nmant:
        raise RuntimeError("Need extended precision for the projection sums")
    basis = basis.astype(np.longdouble)
    def subtract(v):
        a = v[:,mask].astype(np.longdouble)
        return (a - (a@basis)@basis.T).astype(float)
    d = {k: subtract(v) for k,v in data.items()}
    change, final = d["change"], d["end"]
    rms = lambda a: np.sqrt(np.sum(a*a)/a.shape[1])
    dot = lambda a,b: np.sum(a*b)/np.sum(b*b)
    np.testing.assert_allclose(d["start"]+change, final, atol=1.e-9, rtol=1.e-10)
    pred = d["gravity"]+d["adv4"]+d["p4"]
    residual = change-pred
    weights = {k:dot(d[k],change) for k in ("gravity","adv4","p4")}
    weights["residual"] = dot(residual, change)
    np.testing.assert_allclose(sum(weights.values()), 1., atol=1.e-11, rtol=0)
    physical_pred = d["physical_g"] + d["adv4"] + d["p4"]
    return dict(physical_g_projection=dot(d["physical_g"],change),
                physical_g_only_error=rms(change-d["physical_g"])/rms(change),
                physical_endpoint_error=rms(change-physical_pred)/rms(change),
                cells=int(mask.sum()), rms_ms={k:rms(v) for k,v in d.items()},
                projected_on_change=weights, inherited_projection=dot(d["start"],final),
                gravity_only_error=rms(change-d["gravity"])/rms(change),
                endpoint_error=rms(residual)/rms(change),
                stencil_shift=rms(d["adv4"]+d["p4"]-d["adv2"]-d["p2"])/rms(change),
                gravity_half_swing=rms(d["half_swing"])/rms(change))


def measure(data):
    xyz = np.indices((WIDTH-4,)*3,dtype=float)-(WIDTH-5)*.5
    rows = {}
    for radius in (8,16,32,40):
        inside = (xyz**2).sum(axis=0) < radius**2
        x = xyz[:,inside].T
        basis = np.linalg.qr(np.column_stack((np.ones(len(x)),x)),mode="reduced")[0]
        rows[radius] = dict(centred=project(data, inside, basis[:,:1]),
                            nonaffine=project(data, inside, basis))
    return rows


def test():
    x,y,z = np.indices((12,)*3,dtype=float)
    v = np.stack([y, -x, 2*z])
    for order in (2,4):
        adv,p = hydro(np.full_like(x,2.),v,3*x+4*y-z,order,1.)
        np.testing.assert_allclose(adv, core(np.stack([x,y,-4*z])), atol=1.e-13)
        np.testing.assert_allclose(p, np.broadcast_to(np.array([-1.5,-2,.5])[:,None,None,None],p.shape))
    a = dict(velocity=x, gravity=2*y)
    b = dict(velocity=x+12*y, gravity=6*y)
    # In Einstein-de Sitter, d tau = a^(-3/2) da. Integrate a^3 times
    # a physical acceleration equal to 2+3a, with no fitted coefficients.
    lo,hi = .01,.012
    dt,w = physical_weights(lo,hi,[1.,0.,0.])
    np.testing.assert_allclose(dt, 2*(lo**(-.5)-hi**(-.5)),rtol=1.e-13)
    endpoints = [v**3*(2+3*v) for v in (lo,hi)]
    exact = .8*(hi**2.5-lo**2.5)+6/7*(hi**3.5-lo**3.5)
    np.testing.assert_allclose(w@endpoints, exact, rtol=1.e-13,atol=0.)
    r = integrate(a,b,3.,.5,np.array([1.5,1.5]))
    np.testing.assert_allclose(r["change"], r["gravity"])
    np.testing.assert_allclose(r["start"], .5*x)
    return dict(eds_quadrature=True, rotation=True, pressure_gradient=True, linear_force=True, final_units=True)


def run(site, branches):
    assert branches in ("qn","qnl","ql")
    meta = json.loads(Path("site.json").read_text())
    assert meta["site"] == site
    centre = ((np.asarray(meta["original_xyz"])+meta["shift_xyz"])%256)*64+32
    np.testing.assert_array_equal(centre, np.array(meta["shifted_box"])*16384)
    report = dict(site=site, centre=centre.tolist(), inputs={}, fields={}, tests=test())
    fields = {}
    for branch in branches:
        x,first = read(branch+"0",centre,0)
        y,last = read(branch+"1",centre,1)
        np.testing.assert_allclose(first["vunit_ms"]*first["a"],last["vunit_ms"]*last["a"],rtol=1.e-12)
        dt = last["time"]-first["time"]
        if branch != "l":
            np.testing.assert_allclose(dt,152*.0425,rtol=1.e-10)
        report["inputs"][branch] = [first,last]
        assert first["omega"] == last["omega"]
        integral,weights = physical_weights(first["a"], last["a"], first["omega"])
        # The code uses a tabulated scale factor. Normalize to the stored interval.
        np.testing.assert_allclose(integral,dt,rtol=5.e-4,atol=0)
        weights *= dt/integral
        report["inputs"][branch].append(dict(integrated_dt=integral, recorded_dt=dt, weights=weights.tolist()))
        fields[branch] = integrate(x,y,dt,last["vunit_ms"],weights)
        del x,y
        report["fields"][branch] = measure(fields[branch])
    for left,right in ("qn","ql","nl"):
        if right in fields and left in fields:
            delta = {k:fields[left][k]-fields[right][k] for k in fields[left]}
            report["fields"][left+"-"+right] = measure(delta)
    return report


if __name__ == "__main__":
    print(json.dumps(run(*sys.argv[1:]),indent=2,allow_nan=False))
