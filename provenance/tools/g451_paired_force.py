"""Instantaneous force projections for the G451 gas tracer at common epochs."""
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.fft import irfftn, rfftn

from g451_birth_conditions import fields
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from peak_uniform_force import forces
from ramses_snapshot_units import M_PER_KPC, physical_units
from zoom_paired_ages import read_info


def read(path):
    return json.loads(Path(path).read_text())


def cic(grid, pos, mass):
    n = len(grid)
    x = pos*n-.5
    base = np.floor(x).astype(np.int64)
    dx = x-base
    for i,j,k in CHILD_BITS:
        wt = mass.copy()
        index = []
        for axis, offset in enumerate((i,j,k)):
            wt *= dx[:,axis] if offset else 1.-dx[:,axis]
            index.append((base[:,axis]+offset) % n)
        np.add.at(grid, tuple(index), wt)


def dark_matter(p, count):
    grids = {n: np.zeros((n,)*3) for n in (128,256)}
    assert len(p["mass"]) == count > 0
    total = 0.
    for start in range(0,count,262144):
        sl = slice(start,start+262144)
        pos = np.column_stack([p[f"x_{i}"][sl] for i in (1,2,3)])
        mass = p["mass"][sl].astype(float)
        assert np.all((pos>=0)&(pos<1)) and np.all(mass>0)
        if "ptypep" in p:
            assert np.all(p["ptypep"][sl]==0)
        total += mass.sum()
        for grid in grids.values():
            cic(grid,pos,mass)
    for n,grid in grids.items():
        np.testing.assert_allclose(grid.sum(),total,rtol=1e-11)
        grid *= n**3
    return grids


def gas_fields(f,model,summary,*,observer=None):
    # Keep the exact first moment of tagged mass within each force cell.
    out = np.zeros((6,256**3))
    count = 0
    for level in range(8,21):
        key = f"level_{level}"
        if key not in f["amr"]:
            continue
        mesh = f["amr"][key]
        for start in range(0,len(mesh["xg_1"]),32768):
            gas = f["hydro"][key]
            sl = slice(8*start,8*(start+32768))
            idx = np.flatnonzero(mesh["son_flag"][sl]==0)
            if not len(idx):
                continue
            count += len(idx)
            centre = np.column_stack([mesh[f"xg_{i}"][start:start+32768] for i in (1,2,3)])
            cells = 2*grid_parent_coordinates(centre,level)[idx//8]+CHILD_BITS[idx%8]
            parent = np.ravel_multi_index((cells>>(level-8)).T,(256,)*3)
            rho = gas["uold_1"][sl][idx]
            tag = gas["uold_18" if model=="l" else "uold_19"][sl][idx]
            assert np.all((rho>0)&(tag>=-rho*1.e-7)&(tag<=rho*(1+1.e-7)))
            vol = 8.**(-level)
            np.add.at(out[0],parent,vol)
            np.add.at(out[1],parent,rho*vol)
            use = tag!=0
            w = tag[use]*vol
            bins = parent[use]
            x = (cells[use]+.5)/2**level-.5
            if observer is not None and len(w):
                observer.leaves(f, key, sl, idx[use], x, w, rho[use])
            np.add.at(out[2],bins,w)
            for d in range(3):
                np.add.at(out[3+d],bins,w*x[:,d])
    assert count==summary["leaves"] and np.all(out[0]==1./256**3)
    np.testing.assert_allclose(out[1:3].sum(axis=1),
        [summary["gas_mass_box"],summary["tagged_mass_box"]],rtol=1.e-9,atol=0.)
    return out[1:].reshape((5,256,256,256))


def newton(rhs):
    n = len(rhs)
    k = -4.*n*n*np.sin(np.pi*np.fft.fftfreq(n))**2
    lap = k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1]
    lap[0,0,0] = 1.
    phi = rfftn(rhs)/lap
    phi[0,0,0] = 0.
    p = irfftn(phi)
    check = sum(np.roll(p,1,d)+np.roll(p,-1,d)-2*p for d in range(3))*n*n
    err = np.linalg.norm(check-rhs)/np.linalg.norm(rhs)
    assert err < 1.e-9
    return np.array([(np.roll(p,1,d)-np.roll(p,-1,d))*(n/2) for d in range(3)]),err


def measure(data,dm,coeff,a0,denom,*,observer=None):
    n = data.shape[-1]
    w = data[1].ravel()
    idx = np.flatnonzero(w)
    xw = data[2:].reshape(3,-1)[:,idx]/w.sum()
    xw -= xw.sum(axis=1)[:,None]*(w[idx]/w.sum())
    assert abs(xw.sum(axis=1)).max()<1.e-13

    def project(kind, force):
        values = force.reshape(3,-1)[:,idx]
        if observer is not None:
            # xw includes the mass weights and the offset from the tracer centroid.
            observer.field(n, kind, xw.T, values.T)
        return -(xw*values).sum()/denom

    def source(rho):
        return coeff*(rho-rho.mean())

    gas = data[0]*n**3
    if dm is None:
        gn,gq,en,eq = forces(source(gas),a0)
        return dict(gas_newton=project("gas_newton",gn),total=project("total",gq),max_residual=max(en,eq))
    result = {}
    errors = []
    for kind,rho in (("gas_newton",gas),("cdm",dm),("total",gas+dm)):
        field,err = newton(source(rho))
        result[kind] = project(kind,field)
        errors.append(err)
        del field
    np.testing.assert_allclose(result["total"],result["gas_newton"]+result["cdm"],
                               atol=1.e-12,rtol=0.)
    result["max_residual"] = max(errors)
    return result


def sample(path,model,prior,native,*,observer=None):
    run = path.parents[1]
    state = read(run/"summary.json")
    assert state["model"]==model and state["checkpoint_bytes"]==path.stat().st_size
    assert not any(state[k] for k in ("active_stars","cumulative_births","sinks","nonzero_particle_epochs"))
    q = model=="q"
    info = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    with h5py.File(path) as f:
        h = f["header"].attrs
        a,h0,om,ob,box = [h[k].item() for k in ("aexp","h0","omega_m","omega_b","boxlen_ini")]
        np.testing.assert_allclose([a,h0,om],[info["aexp"],info["H0"],info["omega_m"]],rtol=1.e-12)
        np.testing.assert_allclose([a,om,ob,box],[prior["aexp"],.0493017 if q else .315,.0493017,25],rtol=1.e-6)
        assert [h[k].item() for k in ("levelmin","boxlen","nboundary")]==[8,1,0]
        assert h["nstep_coarse"].item()==state["step"]
        count = f["particles"].attrs["npart_total"].item()
        assert count==state["particles"] and (count==0)==q
        data = gas_fields(f,model,state,observer=observer)
        dm = {} if q else dark_matter(f["particles"],count)
    mass = 0. if q else dm[256].mean()
    # The baryon-only header rounds Omega_m and Omega_b differently.
    # Its particle count, checked above, is exactly zero.
    np.testing.assert_allclose(data[0].sum(),ob/om,rtol=1.e-7,atol=0.)
    if q:
        assert mass==0.
        np.testing.assert_allclose(ob/om,1.,rtol=1.e-7,atol=0.)
    else:
        np.testing.assert_allclose(mass,1.-ob/om,rtol=1.e-5,atol=0.)
    hubble = a**2*np.sqrt(om/a**3+info["omega_k"]/a**2+info["omega_l"])
    ref = prior["all_tag"]
    length = 1000*box*a/(h0/100)
    r2 = (ref["rms_proper_kpc"]/length)**2
    np.testing.assert_allclose(data[1].sum(),ref["mass"],rtol=1.e-9,atol=0)
    np.testing.assert_allclose(data[2:].sum(axis=(1,2,3))/ref["mass"]*length,ref["offset_kpc"],atol=1.e-9)
    result = dict(a=a,z=1/a-1,step=state["step"],gas=data[0].sum(),cdm=mass,
                  H_code=hubble,r2=r2,proper_over_H=ref["proper_over_H"])
    a0 = None
    if q:
        cfg = fields(run/"effective.nml",{"mond_type","mond_mu_type","a0_mond","g_ext_mond"})
        assert cfg["mond_type"]==cfg["mond_mu_type"]=="1"
        assert [float(x) for x in cfg["g_ext_mond"].split(",")]==[0.,0.,0.]
        units = physical_units(path,a,box,h0,om)
        a0_si = float(cfg["a0_mond"].replace("d","e"))/100.
        np.testing.assert_allclose(a0_si,1.2e-10,rtol=1.e-12,atol=0)
        a0 = a0_si*units.time_seconds**2/(units.box_kpc*M_PER_KPC)
        assert native["step"]==state["step"]
        np.testing.assert_allclose([a,hubble,r2],[native["a"],native["H_code"],native["all_tag"]["r2"]],rtol=1.e-9,atol=0.)
        result["native"] = native["all_tag"]["inward"]
    for n in (256,128):
        if n==128:
            data = data.reshape(5,128,2,128,2,128,2).sum(axis=(2,4,6))
        result[str(n)] = measure(data,dm.get(n),1.5*om*a,a0,hubble**2*r2,observer=observer)
        print(model,state["step"],n,result[str(n)],flush=True)
    return result


def tests():
    grid = np.zeros((8,)*3)
    cic(grid,np.array([[0.,0.,0.],[.1875,.1875,.1875]]),np.array([8.,2.]))
    assert grid.sum()==10 and grid[1,1,1]==2 and grid[0,0,0]==grid[-1,-1,-1]==1
    n = 32
    angle = 2*np.pi*(np.arange(n)+.63)/n
    wave = np.broadcast_to(np.cos(angle)[:,None,None],(n,)*3)
    gn,gq,_,_ = forces(wave,.07)
    np.testing.assert_allclose(newton(wave)[0],gn,rtol=1.e-10,atol=1.e-13)
    face = -np.sin(angle+np.pi/n)/(2*n*np.sin(np.pi/n))
    for field,exact in ((gn,face),(gq,face*(.5+np.sqrt(.25+.07/abs(face))))):
        cell = .5*(exact+np.roll(exact,1))-exact.mean()
        np.testing.assert_allclose(field[0],np.broadcast_to(cell[:,None,None],wave.shape),
                                   rtol=1.e-11,atol=1.e-13)
        assert abs(field[1:]).max()<1.e-12
    print("PASS periodic mass assignment and both plane-wave forces",flush=True)


if __name__=="__main__":
    tests()
    rates = read("rates.json")
    native = read("moments.json")["qumond"]
    pairs = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        epoch,l,q = line.split()
        if l=="q_only":
            continue
        pair = {}
        for model,path in (("l",l),("q",q)):
            prior, = [r for r in rates[model] if r["epoch"]==epoch]
            pair[model] = sample(Path(path),model,prior,native[len(pairs)])
        np.testing.assert_allclose(pair["l"]["a"],pair["q"]["a"],rtol=1.e-11,atol=0.)
        pairs[epoch] = pair
    assert list(pairs)==["epoch","resume","extend"]
    Path("paired.json").write_text(json.dumps(pairs,indent=2,allow_nan=False)+"\n")
