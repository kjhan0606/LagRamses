"""Mass changes in fixed spheres and instantaneous contributions from bulk motion."""
import json
from pathlib import Path
import re
import struct
import sys

import h5py
import numpy as np

from peak_density_growth import snapshot
from peak_eint_gate import reject_negative_internal_energy
from peak_mass_weights import weights
from peak_paired_shells import dx, radii, target, vertex
from peak_seed_force_audit import read
from ramses_snapshot_units import physical_units

N = 2**14
AP = np.cbrt(3.e6/(4*np.pi))
CORE = (slice(2, -2),)*3


def derivative(f, axis, order):
    def side(i):
        sl = list(CORE)
        sl[axis] = slice(2+i, len(f)-2+i)
        return f[tuple(sl)]
    diff = side(1)-side(-1)
    if order == 2:
        return .5*N*diff
    assert order == 4
    return N*(8*diff-side(2)+side(-2))/12


def split(d, v, order):
    # d is the density contrast. Differentiate on the common L14 grid.
    rho = 1+d
    grad = np.stack([derivative(d, j, order) for j in range(3)])
    net = -sum(derivative(rho*v[j], j, order) for j in range(3))
    compression = -rho[CORE]*sum(derivative(v[j], j, order) for j in range(3))
    advection = -sum(v[j][CORE]*grad[j] for j in range(3))
    return net, compression, advection, grad


def average(f, w):
    n = len(w)//2
    k = len(f)//2
    assert k >= n
    return np.sum(f[(slice(k-n, k+n),)*3]*w)


def terms(d, v, parts, w, bulk_weight):
    net, comp, adv, grad = parts
    rho = 1+d[CORE]
    mass = average(rho, bulk_weight)
    bulk = np.array([average(u[CORE]*rho, bulk_weight) for u in v])/mass
    net, comp, adv = [average(t,w) for t in (net,comp,adv)]
    translation = -sum(speed*average(g,w) for speed,g in zip(bulk,grad))
    return dict(net=net, compression=comp, translation=translation,
                relative_advection=adv-translation, stencil_remainder=net-comp-adv)


def control():
    pos = (np.indices((20,)*3)-9.5)/N
    d = 12*pos[0] - 7*pos[2]
    w = weights(4, 8, 16)[0]
    shift = np.array([2.,-1.,3.])[:,None,None,None]
    for order in (2,4):
        def apply(d,v):
            return terms(d, v, split(d, v, order), w, w)
        a = apply(d, np.broadcast_to(shift,pos.shape))
        np.testing.assert_allclose([a["net"],a["translation"],a["compression"]],[-3,-3,0],atol=1e-10,rtol=0)
        b = apply(0*d,-2*pos+shift)
        np.testing.assert_allclose([b["net"],b["compression"],b["translation"]],[6,6,0],atol=1e-10,rtol=0)
        # The contribution relative to the bulk is invariant under a uniform velocity shift.
        c,e = apply(d,-2*pos),apply(d,-2*pos+shift)
        np.testing.assert_allclose([c[k] for k in ("compression","relative_advection","stencil_remainder")],
                                   [e[k] for k in ("compression","relative_advection","stencil_remainder")],atol=1e-10)


def evaluate(d, v, windows, order):
    assert d.shape==(132,)*3 and (d>-1).all() and np.isfinite(v).all()
    parts = split(d,v,order)
    out = {}
    for r,(w,outer) in windows.items():
        row = terms(d,v,parts,w,w)
        if outer is not None:
            row["translation_2R"] = terms(d,v,parts,w,outer)["translation"]
        out[r] = row
    return out


def run(site, mode):
    assert mode == "early"
    centre = vertex(site)
    ref = json.loads(Path("mass.json").read_text())
    assert ref["site"] == site and ref["step"] == 8
    windows = {r:(weights(r,r,16)[0],weights(2*r,2*r,16)[0]) for r in radii}
    windows[AP] = weights(AP,64,16)[0],None
    for w,_ in windows.values():
        np.testing.assert_allclose(w.sum(),1,rtol=1e-12)
    rows = {r:dict(comoving_kpc_h=r*dx,models={}) for r in windows}
    elapsed = {}
    for m in "qnl":
        root = Path(site,m)
        logs = [(root/f"rank_{i}.log").read_text() for i in range(8 if m=="l" else 16)]
        reject_negative_internal_energy(logs)
        name = "l" if m=="l" else "q"
        def initial(field):
            return read(name,root=site,centre=centre,field=field,padding=2).astype(float)
        d0 = initial("ic_deltab")
        with Path(site,name,"ic14/ic_deltab").open("rb") as f:
            header = struct.unpack("<4i9fi",f.read(56))
        with Path(site,name,"ic8/ic_deltab").open("rb") as f:
            base = struct.unpack("<4i9fi",f.read(56))
        assert base[0] == base[-1] == 48 and base[1:4] == (256,)*3
        assert base[8:12] == header[8:12] and 256*base[4] == N*header[4]
        # init_time.kjhan uses the stored GRAFIC cell spacing and H0.
        box_ic = 256*base[4]*(base[11]/100)
        np.testing.assert_allclose(box_ic,100.,rtol=np.finfo(np.float32).eps,atol=0)
        a0 = header[8]
        np.testing.assert_allclose(a0,.01,rtol=1e-7)
        v0 = np.stack([initial("ic_velb"+k) for k in "xyz"])*a0/(100*box_ic)
        a,d,v = snapshot(m,1,8,root=root,centre=centre,velocity=True,padding=2)
        np.testing.assert_allclose(a,target,atol=0,rtol=1e-11)
        file = root/"output_00001/data_00001.h5"
        with h5py.File(file) as f:
            attrs = f["header"].attrs
            end,box,h,om,ob = [attrs[k].item() for k in ("time","boxlen_ini","h0","omega_m","omega_b")]
            np.testing.assert_allclose(box,box_ic,rtol=1.e-13,atol=0)
            units = physical_units(file,a,box,h,om)
            cell = units.mass_msun*(ob/om)/N**3
            if m!="l":
                assert attrs["qumond_force_enabled"].item()==int(m=="q")
        v *= a/(100*box)
        if m=="l":
            clocks = re.findall(r"\[RAR_FRW_CLOCK\] level=\s*14 end=\s*(\S+) dt=\s*(\S+)",logs[0])
            ends,steps = np.array(clocks,dtype=float).T
            assert len(ends)==9 and (steps>0).all()
            np.testing.assert_allclose(ends[:-1],ends[1:]-steps[1:],rtol=0,atol=2e-12)
            np.testing.assert_allclose(ends[-1],end,rtol=0,atol=2e-12)
            dt = steps.sum()
        else:
            start = float(logs[0].split("RAR_QUMOND_EVOLVE_BEGIN_V1",1)[1].split()[1])
            dt = end-start
            np.testing.assert_allclose(dt,8*.0425,atol=1e-11,rtol=0)
        elapsed[m] = dt
        for order in (4,2):
            first = evaluate(d0,v0,windows,order)
            last = evaluate(d,v,windows,order)
            for r,(w,_) in windows.items():
                scale = cell*(4*np.pi*r**3/3)
                ml = rows[r]["models"].setdefault(m,{})
                pred = {k:.5*dt*scale*(first[r][k]+last[r][k]) for k in first[r]}
                if order==4:
                    change = scale*average((d-d0)[CORE],w)
                    ml.update(mean_msun=scale,initial_msun=scale*(1+average(d0[CORE],w)),
                              change_msun=change,endpoint_msun=pred,unexplained_msun=change-pred["net"])
                    if r==AP:
                        old = ref["fine"]
                        np.testing.assert_allclose([ml["initial_msun"],change],
                            [old["initial_msun"][name], old["change_msun"][m]],rtol=1e-10,atol=1e-6)
                else:
                    ml["second_order_msun"] = pred
    for row in rows.values():
        q,n,l = [row["models"][m] for m in "qnl"]
        delta = q["change_msun"]-n["change_msun"]
        row["gravity_msun"] = delta
        row["initial_L_minus_Q_msun"] = l["initial_msun"]-q["initial_msun"]
        row["growth_L_minus_Q_msun"] = l["change_msun"]-q["change_msun"]
        for k in ("endpoint_msun","second_order_msun"):
            row["gravity_"+k] = {t:u-n[k][t] for t,u in q[k].items()}
    np.testing.assert_allclose(rows[AP]["gravity_msun"],ref["fine"]["q_minus_newton_msun"],atol=1e-6,rtol=1e-10)
    return dict(site=site,aexp=target,elapsed_code=elapsed,box_mpc_h=box_ic,rows=list(rows.values()),
                scope="Two endpoint estimates in fixed comoving spheres. The discrete product rule and time integration have separate residuals.")


if __name__=="__main__":
    assert not sys.flags.optimize
    control()
    print(json.dumps(run(*sys.argv[1:]),indent=2,allow_nan=False))
