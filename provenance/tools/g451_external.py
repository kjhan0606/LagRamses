"""Uniform Newtonian field offsets at fixed G451 density and tidal tensor."""
from pathlib import Path
import json

import h5py
import numpy as np

from g451_expansion import N, read, regions, restrict
from g451_mode_forces import checks, projection
from peak_uniform_force import forces
from ramses_snapshot_units import M_PER_KPC, physical_units


def plane_test():
    """An oblique applied field changes both |g| and the normal flux."""
    checks()
    n, a0 = 32, .07
    angle = 2*np.pi*(np.arange(n)+.63)/n
    face = -np.sin(angle+np.pi/n)/(2*n*np.sin(np.pi/n))
    for axis in range(3):
        shape = [1]*3
        shape[axis] = n
        source = np.broadcast_to(np.cos(angle).reshape(shape), (n,)*3)
        gn, gq, _, _ = forces(source, a0)
        zero = forces(source, a0, external=np.zeros(3))
        np.testing.assert_array_equal(zero[1], gq)
        for sign in (-1,1):
            ext = sign*np.array([.013, -.05, .079])
            nf, qf, _, _ = forces(source, a0, external=ext)
            np.testing.assert_array_equal(gn, nf)
            total = face+ext[axis]
            mag = np.sqrt(total**2+np.delete(ext, axis)@np.delete(ext, axis))
            flux = total*(.5+np.sqrt(.25+a0/mag))
            exact = .5*(flux+np.roll(flux,1))-flux.mean()
            np.testing.assert_allclose(qf[axis], np.broadcast_to(exact.reshape(shape),source.shape),
                                       rtol=1e-11, atol=1e-13)
            assert abs(np.delete(qf,axis,axis=0)).max()<1e-12
    print("PASS oblique external fields and sign conventions on three axes", flush=True)


def measure(path, ref, sites):
    summary = read(path.parents[1]/"summary.json")
    assert summary["model"]=="q" and summary["checkpoint_bytes"]==path.stat().st_size
    assert summary["particles"]==summary["sinks"]==summary["active_stars"]==0
    with h5py.File(path) as f:
        h = f["header"].attrs
        a,h0,om,box = [float(h[k].item()) for k in ("aexp","h0","omega_m","boxlen_ini")]
        np.testing.assert_allclose([a,om,box],[ref["aexp"],.0493017,25],rtol=1e-7,atol=0)
        assert h["qumond_source_generation"].item()==summary["step"]
        rho = restrict(f,summary)[0].copy()
    units = physical_units(path,a,box,h0,om)
    dx = units.box_kpc*M_PER_KPC/N
    norm = N*dx/units.time_seconds**2
    np.testing.assert_allclose(norm,ref["code_accel_m_s2"],rtol=1e-11,atol=0)
    a0 = ref["a0_m_s2"]
    rhs = (rho-rho.mean())*(1.5*om*a)
    rhs -= rhs.mean()
    result = dict(z=1/a-1, dx_proper_kpc=dx/M_PER_KPC, tests={})
    samples = {}
    for key,xyz in sites.items():
        mass = rho[tuple(xyz.T)]
        pos = ((xyz-xyz[0]+N//2)%N-N//2)*dx
        samples[key] = pos,mass
    del rho

    def solve(label, offset):
        entry = dict(offset_over_a0=(offset/a0).tolist(), apertures={})
        gn,gq,en,eq = forces(rhs,a0/norm,external=offset/norm)
        entry.update(residual_N=float(en), residual_Q=float(eq))
        for key,xyz in sites.items():
            pos,mass = samples[key]
            # Add the offset explicitly to Newtonian gravity. The relative
            # projection must be invariant even before removing the bulk.
            n = gn[(slice(None),*xyz.T)].T*norm+offset
            q = gq[(slice(None),*xyz.T)].T*norm
            base = ref["sites"][key]["full"]
            pn = projection(pos,n,mass,ref["H_s"])
            pq = projection(pos,q,mass,ref["H_s"])
            np.testing.assert_allclose(pn["inward"],base["newton"]["inward"],rtol=0,atol=1e-12)
            np.testing.assert_allclose(pn["bulk_m_s2"],offset+base["newton"]["bulk_m_s2"],
                                       rtol=1e-11,atol=1e-24)
            if label=="base":
                np.testing.assert_allclose(pq["inward"],base["qumond"]["inward"],rtol=0,atol=1e-12)
            entry["apertures"][key] = dict(C_N=pn["inward"], C_Q=pq["inward"],
                mean_N_over_a0=float(np.linalg.norm(pn["bulk_m_s2"])/a0),
                rms_N_over_a0=pn["rms_relative_m_s2"]/a0,
                rms_Q_over_a0=pq["rms_relative_m_s2"]/a0,
                delta_C_Q=pq["inward"]-base["qumond"]["inward"])
        result["tests"][label] = entry
        print(result["z"],label,entry["apertures"]["g451_4"],entry["apertures"]["q_parent_4"],flush=True)

    solve("base",np.zeros(3))
    for site in ("g451","q_parent"):
        key = site+"_4"
        bulk = np.array(ref["sites"][key]["full"]["newton"]["bulk_m_s2"])
        for label,sign in (("cancel",-1),("double",1)):
            name = site+"_"+label
            solve(name,sign*bulk)
            row = result["tests"][name]["apertures"][key]
            np.testing.assert_allclose(row["mean_N_over_a0"],(1+sign)*np.linalg.norm(bulk)/a0,
                                       rtol=1e-10,atol=1e-13)
    return result


if __name__=="__main__":
    plane_test()
    _,sites = regions()
    full = read("mode_forces.json")
    epochs = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,_,q = line.split()
        if stage in ("extend","step621"):
            epochs[stage] = measure(Path(q), full[stage], sites)
    assert list(epochs)==["extend","step621"]
    Path("response.json").write_text(json.dumps(epochs,indent=2,allow_nan=False)+"\n")
