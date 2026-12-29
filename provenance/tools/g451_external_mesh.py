"""Test the fixed-field contrast on eight coarsenings and a spectral grid."""
from itertools import product
from pathlib import Path
import json

import h5py
import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.ndimage import map_coordinates

import peak_external_field as spectral
from g451_expansion import N, read, regions, restrict
from g451_mode_forces import projection
from peak_uniform_force import forces
from ramses_snapshot_units import M_PER_KPC

PHASES = tuple(product((0,1), repeat=3))
LABELS = ("base", "g451_cancel", "g451_double")


def coarse(d, shift):
    n = len(d)//2
    shifted = np.roll(d, tuple(-s for s in shift), axis=(0,1,2))
    return shifted.reshape(n,2,n,2,n,2).mean(axis=(1,3,5))


def interpolate(grid, xyz, shift):
    # A coarse centre is at fine index 2i + shift + 1/2.
    coords = ((xyz-shift-.5)/2).T
    return np.column_stack([map_coordinates(v,coords,order=1,mode="grid-wrap") for v in grid])


def spectral_newton(rhs):
    # Use a unit box for differentiation and normalize accelerations by a0.
    k, k2 = spectral.wave(len(rhs))
    phi = (1j/spectral.L)*rfftn(rhs)/k2
    return [irfftn(q*phi) for q in k],k,k2


def checks():
    n = 16
    xyz = np.indices((n,)*3,dtype=float)
    for s in PHASES:
        points = np.array([[3,6,5],[7,8,11],[4,9,8]])
        block = [coarse(v,s) for v in xyz]
        np.testing.assert_allclose(interpolate(block,points,s),points,rtol=0,atol=0)
        np.testing.assert_allclose(interpolate(block,points+n,s),points,rtol=0,atol=0)
        impulse = np.zeros((n,)*3)
        impulse[-1,-1,-1] = 1.
        assert coarse(impulse,s)[-1,-1,-1]==.125
        assert coarse(impulse,s).sum()==.125
    for d in range(3):
        phase = 2*np.pi*(xyz[d]+.13)/n
        g,k,k2 = spectral_newton(np.cos(phase))
        exact = -np.sin(phase)/(2*np.pi)
        np.testing.assert_allclose(g[d],exact,atol=1e-14,rtol=0)
        # In 1D the spectral projection passes the longitudinal flux
        # except its uniform term and the explicitly masked Nyquist plane.
        ext = np.array([-.021,.04,.027])
        flux = (exact+ext[d])*(.5+np.sqrt(.25+
            1./np.sqrt((exact+ext[d])**2+np.delete(ext,d)@np.delete(ext,d))))
        alt = (-1.)**xyz[d]
        expected = flux-flux.mean()-alt*(flux*alt).mean()
        q = spectral.solve(g,ext,k,k2)
        np.testing.assert_allclose(q[d],expected,atol=1e-13,rtol=0)
        for i in range(3):
            if i!=d:
                assert abs(q[i]).max()<1e-13
    print("PASS phase, periodic interpolation and spectral oblique plane waves",flush=True)


def compare(path, sites, ref, prior):
    state = read(path.parents[1]/"summary.json")
    assert state["model"]=="q" and state["checkpoint_bytes"]==path.stat().st_size
    assert state["particles"]==state["active_stars"]==state["sinks"]==0
    with h5py.File(path) as f:
        h = f["header"].attrs
        a,om = (h[key].item() for key in ("aexp","omega_m"))
        np.testing.assert_allclose([a,om,1/a-1],[ref["aexp"],.0493017,prior["z"]],rtol=1e-7)
        assert h["qumond_source_generation"].item()==state["step"]
        rho = restrict(f,state)[0].copy()
    dx = prior["dx_proper_kpc"]*M_PER_KPC
    a0 = ref["a0_m_s2"]
    samples = {}
    for key, xyz in sites.items():
        samples[key] = ((xyz-xyz[0]+N//2)%N-N//2)*dx, rho[tuple(xyz.T)]
    scale = ref["code_accel_m_s2"]/a0
    rhs = (rho-rho.mean())*(1.5*om*a*scale)
    rhs -= rhs.mean()
    del rho
    ext = [np.array(prior["tests"][label]["offset_over_a0"]) for label in LABELS]
    assert np.linalg.norm(ext[0])==0 and np.linalg.norm(ext[1])>0
    np.testing.assert_array_equal(ext[1],-ext[2])
    rows = {}

    def record(name, pull, solve):
        rows[name] = out = {}
        for label,offset in zip(LABELS,ext):
            gn,gq = solve(offset)
            for key,xyz in sites.items():
                pos, mass = samples[key]
                def C(field):
                    return float(projection(pos,field*a0,mass,ref["H_s"])["inward"])
                cn = C(pull(gn,xyz)+offset)
                cq = C(pull(gq,xyz))
                if label=="base":
                    out[key] = {"C_N":cn}
                np.testing.assert_allclose(cn,out[key]["C_N"],rtol=0,atol=1e-12)
                out[key][label] = cq
            del gn,gq
        print(prior["z"],name,out["q_parent_4"],flush=True)

    for s in PHASES:
        low = coarse(rhs,s)
        assert abs(low.mean())<1e-13*low.std()
        record("fv128_"+"".join(map(str,s)),lambda grid,x:interpolate(grid,x,s),
               lambda offset:forces(low,1.,external=offset)[:2])
    g,k,k2 = spectral_newton(rhs)
    record("spectral256",lambda grid,x:np.column_stack([v[tuple(x.T)] for v in grid]),
           lambda offset:(g,spectral.solve(g,offset,k,k2)))
    rows["fv256"] = {}
    for key in sites:
        old = prior["tests"]
        rows["fv256"][key] = {"C_N":old["base"]["apertures"][key]["C_N"],
                             **{l:old[l]["apertures"][key]["C_Q"] for l in LABELS}}
    for method, entries in rows.items():
        for key, vals in entries.items():
            for label in LABELS[1:]:
                vals[label+"_ratio"] = vals[label]/vals["base"]
                vals[label+"_delta"] = vals[label]-vals["base"]
    metrics = {}
    for key in sites:
        metrics[key] = {}
        for column in rows["fv256"][key]:
            values = [v[key][column] for m,v in rows.items() if m.startswith("fv128")]
            assert len(values)==8
            metrics[key][column] = [rows["fv256"][key][column],rows["spectral256"][key][column],
                                    min(values), max(values)]
    return dict(z=prior["z"],offset_over_a0=[v.tolist() for v in ext],
                columns=["fv256","spectral256","min_fv128","max_fv128"],metrics=metrics,rows=rows)


if __name__=="__main__":
    checks()
    _,sites = regions()
    ref, prior = read("mode_forces.json"), read("response.json")
    data = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,_,path = line.split()
        if stage in ("extend","step621"):
            data[stage] = compare(Path(path),sites,ref[stage],prior[stage])
    assert list(data)==["extend","step621"]
    Path("mesh.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
