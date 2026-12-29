"""Compare the instantaneous expansion of gas at two fixed sites in G451.

Use one resolution for both sites. Average density and momentum over each
level-8 cell before computing peculiar velocities. Spatial moments describe
the gas present at one time, not the time derivative in an open aperture.
"""
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid
from ramses_snapshot_units import M_PER_KPC, physical_units
from zoom_paired_ages import read_info


N = 256
SHAPE = (N,)*3


def read(name):
    return json.loads(Path(name).read_text())


def regions():
    cells = np.genfromtxt("parent_cells.csv.gz", names=True, delimiter=",")
    xyz = np.column_stack([cells[k] for k in ("ix", "iy", "iz")]).astype(int)
    assert len(np.unique(xyz, axis=0)) == len(xyz) == 2015
    assert np.ptp(xyz, axis=0).max() < N//2 and np.all((xyz>=0) & (xyz<N))
    ref = read("registration.json")["candidates"][0]
    shifts = read("shifts.json")
    q = (np.array(ref["final_cell"]) - shifts["old_shift_xyz"]
         + read("seed.json")["shift_xyz"]) % N
    np.testing.assert_array_equal(q, [190, 234, 38])
    centres = {"g451":np.rint(xyz.mean(axis=0)).astype(int), "q_parent":q}
    sites = {"trace":xyz}
    delta = np.mgrid[-8:9,-8:9,-8:9].reshape(3,-1).T
    for name, centre in centres.items():
        for radius, count in ((2,33), (4,257), (8,2109)):
            neighbours = delta[(delta**2).sum(axis=1) <= radius**2]
            assert len(neighbours)==count
            sites[f"{name}_{radius}"] = (neighbours + centre) % N
    assert not np.intersect1d(*[np.ravel_multi_index(sites[k].T, SHAPE)
                                for k in ("trace","q_parent_8")]).size
    return {k:v.tolist() for k,v in centres.items()}, sites


def fundamental(field):
    """Return the six signed fundamental modes, using their three positive k."""
    n = len(field)
    assert field.shape == (n,)*3 and n > 4
    phase = np.exp(-2j*np.pi*np.arange(n)/n)
    coeff = np.array([phase @ field.mean(axis=tuple(i for i in range(3) if i!=j))/n
                      for j in range(3)])
    var = float(np.var(field))
    power = float(2*np.vdot(coeff,coeff).real)
    assert np.isfinite(var) and power <= var*(1+1e-10)+1e-25
    return coeff, var, power


def dilation(x, v, mass, hubble):
    """H-normalized instantaneous logarithmic growth of the rms proper radius."""
    w = mass/mass.sum()
    r = x - w @ x
    u = v - w @ v
    rr = (r.T * w) @ r
    rv = (r.T * w) @ u
    scale = float(np.trace(rv)/(hubble*np.trace(rr)))
    # Extremes of (n.RV.n)/(H n.RR.n) over all projection directions.
    chol = np.linalg.cholesky(rr)
    a = np.linalg.solve(chol, (rv+rv.T)*.5/hubble)
    rates = np.linalg.eigvalsh(np.linalg.solve(chol,a.T))
    assert rates[0]-1e-10 <= scale <= rates[-1]+1e-10
    return dict(peculiar_over_H=scale, proper_over_H=1+scale,
                principal_proper_over_H=(1+rates).tolist(), rms_kpc=float(np.sqrt(np.trace(rr))),
                bulk_kms=(w @ v).tolist())


def check():
    # A known Fourier mixture, with a nonzero mean, tests the ±k normalization.
    a,b,c = np.mgrid[:12,:12,:12]*2*np.pi/12
    f = 4+np.cos(a)-2*np.sin(b)+np.sin(2*c)
    co, var, power = fundamental(f)
    np.testing.assert_allclose(co, [.5,1j,0], atol=1e-14)
    np.testing.assert_allclose([var,power], [3.,2.5], atol=1e-14)
    # Translation and solid-body rotation leave the radius rate unchanged.
    pos = np.stack([a,b,c],axis=-1).reshape(-1,3)
    w = f.ravel()
    v = np.cross([1.,2.,3.],pos)-1.25*pos+[4.,3.,2.]
    rate = dilation(pos,v,w,2.5)["proper_over_H"]
    np.testing.assert_allclose(rate,.5,atol=1e-13,rtol=0)
    v = pos*[-3.,-2.,1.]
    rate = dilation(pos,v,np.ones(len(pos)),2.)["principal_proper_over_H"]
    np.testing.assert_allclose(rate,[-.5,0,1.5],atol=1e-13,rtol=0)


def measure(fields, sites, dx, hubble):
    density = fields[0]
    assert np.isfinite(fields).all() and density.min() > 0 and hubble > 0
    separate = [fundamental(field) for field in fields]
    coeff, var, power = map(np.asarray,zip(*separate))
    assert var[0]>0 and var[1:].sum()>0
    result = dict(cell_kpc=dx, H_kms_kpc=hubble, gas_mean=float(density.mean()),
                  sigma_density=float(np.sqrt(var[0])), rms_velocity_kms=float(np.sqrt(var[1:].sum())),
                  fundamental_density_fraction=float(power[0]/var[0]),
                  fundamental_velocity_fraction=float(power[1:].sum()/var[1:].sum()),
                  gas_peak_over_mean=float(density.max()),
                  peak_xyz=[int(v) for v in np.unravel_index(density.argmax(),SHAPE)],
                  sites={})
    for name,xyz in sites.items():
        values = fields[(slice(None),*xyz.T)].T
        rho,v = values[:,0],values[:,1:]
        approx = 2*(np.exp((2j*np.pi/N)*xyz) @ coeff.T).real
        r = ((xyz-xyz[0]+N//2)%N-N//2)*dx
        full = dilation(r,v,rho,hubble)
        first = dilation(r,approx[:,1:],rho,hubble)["peculiar_over_H"]
        rest = dilation(r,v-approx[:,1:],rho,hubble)["peculiar_over_H"]
        np.testing.assert_allclose(first+rest,full["peculiar_over_H"],rtol=0,atol=2e-13)
        result["sites"][name] = dict(cells=len(xyz), mean_over_cosmic=float(rho.mean()),
                                    peak_over_cosmic=float(rho.max()),
                                    fundamental_delta=float(approx[:,0].mean()),
                                    fundamental_peculiar_over_H=first,
                                    residual_peculiar_over_H=rest, **full)
    return result


def initial_grid(model, sites):
    seed = read("seed.json")
    directory = Path(seed["seed"])/model/"ics/level_008"
    om = .315 if model=="l" else .0493017
    data = np.empty((4,*SHAPE))
    for j,name in enumerate(("deltab","velbx","velby","velbz")):
        array,offset = grid(directory/f"ic_{name}",99,8,omega_m=om)
        assert array.shape == SHAPE and not offset.any()
        data[j] = array.T
    block = seed["level_8"]
    key = "mean_left" if model=="l" else "mean_right"
    expected = block["density_contrast"][key]+block["peculiar_velocity_kms"][key]
    np.testing.assert_allclose(data[(slice(None),*sites["trace"].T)].mean(axis=1),
                               expected,atol=1e-13,rtol=1e-11)
    data[0] += 1.
    a = .01
    dx = 25./.6736/N*1000*a
    hubble = 67.36*np.sqrt(om/a**3+1.-om)/1000
    return a, data, dx, hubble


def initial(model, sites):
    a, data, dx, hubble = initial_grid(model, sites)
    return dict(aexp=a, redshift=99., **measure(data,sites,dx,hubble))


def restrict(f, expected, *, with_gravity=False):
    """Sum mass, momentum and optionally mass times acceleration on level 8."""
    data = np.zeros((8 if with_gravity else 5,N**3))
    leaves = 0
    for lev in range(8,21):
        key = f"level_{lev}"
        if key not in f["amr"]:
            continue
        mesh, gas = f["amr"][key], f["hydro"][key]
        weight = 8.**(8-lev)
        for i in range(0,len(mesh["xg_1"]),32768):
            sl = slice(8*i, 8*(i+32768))
            flags = mesh["son_flag"][sl]
            assert np.all((flags==0) | (flags==1))
            idx = np.flatnonzero(flags==0)
            if not len(idx):
                continue
            leaves += len(idx)
            xyz = np.column_stack([mesh[f"xg_{j}"][i:i+32768] for j in (1,2,3)])
            coord = 2*grid_parent_coordinates(xyz,lev)[idx//8]+CHILD_BITS[idx%8]
            ids = np.ravel_multi_index((coord >> (lev-8)).T, SHAPE)
            np.add.at(data[0],ids,weight)
            for j in range(1,5):
                value = gas[f"uold_{j}"][sl][idx]
                if j==1:
                    assert np.all(value>0)
                    if with_gravity:
                        gravity = f["gravity"][key]
                        for axis in (1,2,3):
                            acc = gravity[f"f_{axis}"][sl][idx]
                            assert np.isfinite(acc).all()
                            np.add.at(data[4+axis],ids,value*acc*weight)
                np.add.at(data[j],ids,value*weight)
    assert leaves == expected["leaves"] and np.all(data[0]==1.)
    np.testing.assert_allclose(data[1].mean(),expected["gas_mass_box"],rtol=1e-11,atol=0)
    return data[1:].reshape((-1,*SHAPE))


def evolved_grid(path,model,ref,region):
    run = path.parent.parent
    summary = json.loads((run/"summary.json").read_text())
    assert summary["model"] == model and ref["step"] == region["step"] == summary["step"]
    assert ref["leaves"] == summary["leaves"] and path.stat().st_size == summary["checkpoint_bytes"]
    assert region["active_stars"] == region["births"] == 0
    meta = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    with h5py.File(path,"r") as f:
        h = f["header"].attrs
        assert [h[k].item() for k in ("nstep_coarse","levelmin","nlevelmax","nboundary",
                                      "boxlen")] == [ref["step"],8,20,0,1]
        a,h0,om,ob,box = [h[k].item() for k in ("aexp","h0","omega_m","omega_b","boxlen_ini")]
        np.testing.assert_allclose([a,h0,om,a], [meta["aexp"],meta["H0"],meta["omega_m"],region["aexp"]],
                                   rtol=1.e-12,atol=0)
        np.testing.assert_allclose([box,om,ob], [25.,.315 if model=="l" else .0493017,.0493017],
                                   rtol=1.e-6,atol=0)
        data = restrict(f,summary)
    hubble = h0*np.sqrt(om/a**3+meta["omega_k"]/a**2+meta["omega_l"])/1000
    units = physical_units(path,a,box,h0,om)
    np.testing.assert_allclose(units.box_kpc,region["box_kpc"],rtol=1.e-12)
    data[1:] /= data[0]
    data[1:] *= units.box_kpc*M_PER_KPC/units.time_seconds/1000
    data[0] *= om/ob
    return a, data, units.box_kpc/N, hubble


def evolved(path,model,sites,ref,region):
    return evolved_sites(evolved_grid(path,model,ref,region),sites,ref,region)


def evolved_sites(grid,sites,ref,region):
    a,data,dx,hubble = grid
    result = measure(data,sites,dx,hubble)
    target = region.get("regions",region)["full"]
    trace = result["sites"]["trace"]
    np.testing.assert_allclose([trace["mean_over_cosmic"],trace["peak_over_cosmic"]],
                               [target["density_over_mean"],target["max_density_over_mean"]],
                               rtol=1e-11,atol=0)
    # Do not require future peaks to remain outside the zoom or on level 8.
    peak = max((s["peak"] for s in ref["zones"].values() if s["leaves"]),
               key=lambda p:p["nh_cm3"])
    leaf_max = peak["nh_cm3"]/ref["nbar_cm3"]
    assert result["gas_peak_over_mean"] <= leaf_max*(1+1.e-11)
    if peak["level"]==8:
        pos = tuple(np.floor(np.array(peak["xyz_box"])*N).astype(int))
        np.testing.assert_allclose([result["gas_peak_over_mean"],data[0][pos]],leaf_max,
                                   rtol=1e-12,atol=0)
    return dict(aexp=a,redshift=1/a-1,step=ref["step"],**result)


def main():
    check()
    centres,sites = regions()
    results = dict(seed={m:initial(m,sites) for m in ("l","q")})
    history = read("region_history.json")
    history["step621"] = read("report.json")
    coverage = read("coverage.json")
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,l,q = line.split()
        assert stage not in results and (l=="q_only") == (stage=="step621")
        results[stage] = {}
        for m,p in (("l",l),("q",q)):
            if p=="q_only":
                continue
            row = evolved(Path(p),m,sites,coverage[stage][m],history[stage]["models"][m])
            print(stage,m,row["fundamental_density_fraction"],
                  row["sites"]["trace"]["proper_over_H"],row["sites"]["q_parent_4"]["proper_over_H"],
                  flush=True)
            results[stage][m] = row
    assert list(results)==["seed","epoch","resume","extend","step621"]
    assert sum(map(len,results.values()))==9
    ref = read("measurements.json")["prestellar_gas"]["q"]["full"]
    bulk = results["step621"]["q"]["sites"]["trace"]["bulk_kms"]
    np.testing.assert_allclose(np.linalg.norm(bulk),ref["bulk_kms"],rtol=1e-11,atol=0)
    output = dict(centres=centres, epochs=results)
    Path("expansion.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
