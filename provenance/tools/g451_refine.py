"""Reconstruct the mass terms for refining level 12 in saved G451 states."""
from pathlib import Path
import json

import h5py
import numpy as np

from g451_birth_conditions import X, MH, fields, check_binary
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units

LEVEL = 12
N = 2**LEVEL
BLOCK = 262144


def deposit(result, index, lower, xyz, n):
    """CIC particle counts on a sparse set of occupied octs. No renormalization."""
    x = xyz*n-.5
    left = np.floor(x).astype(np.int64)
    frac = x-left
    for corner in CHILD_BITS:
        loc = (left+corner)%n
        parent = loc//2-lower
        inside = np.all((parent>=0)&(parent<index.shape),axis=1)
        rows = np.full(len(loc),-1,dtype=int)
        rows[inside] = index[tuple(parent[inside].T)]
        use = rows>=0
        address = 8*rows[use]+(loc[use]%2)@np.array([1,2,4])
        mass = np.prod(np.where(corner,frac[use],1-frac[use]),axis=1)
        np.add.at(result,address,mass)


def test():
    n = 8
    xyz = np.array([[0.,0.,0.],[1.,1.,1.],[.0625,.0625,.0625],[.56,.503,.27]])
    index = np.arange(64).reshape(4,4,4)
    target = np.zeros(n**3)
    deposit(target,index,np.zeros(3,int),xyz,n)
    cells = (2*np.indices((4,)*3).reshape(3,-1).T[:,None]+CHILD_BITS).reshape(-1,3)
    dx = (cells[:,None]+.5)-xyz*n
    exact = np.maximum(0,1-abs(dx-np.rint(dx/n)*n)).prod(axis=-1).sum(axis=1)
    np.testing.assert_allclose(target,exact,rtol=0,atol=1e-14)
    np.testing.assert_allclose(target.sum(),len(xyz))
    target[:] = 0
    index[2,2,1] = -1
    deposit(target,index[1:,1:,1:],np.ones(3,int),xyz,n)
    assert 0<target.sum()<1 and target[:8].sum()==0
    print("PASS direct CIC weights, periodic seam and incomplete oct coverage",flush=True)


def counts(f, cut, expected):
    mesh = f["amr/level_12"]
    pos = np.column_stack([mesh[f"xg_{i}"][:] for i in (1,2,3)])
    centres = grid_parent_coordinates(pos,LEVEL)
    lo = centres.min(axis=0)
    shape = centres.max(axis=0)-lo+1
    assert np.prod(shape)<300_000_000
    index = np.full(shape,-1,dtype=np.int32)
    index[tuple((centres-lo).T)] = np.arange(len(pos),dtype=np.int32)
    assert np.count_nonzero(index>=0)==len(pos)
    p = f["particles"]
    total = len(p["mass"])
    cic = np.zeros(8*len(pos))
    selected = 0
    for i in range(0,total,BLOCK):
        sl = slice(i,i+BLOCK)
        assert np.all(p["ptypep"][sl]==0)
        mass = p["mass"][sl]
        assert np.isfinite(mass).all() and mass.min()>0
        use = mass<cut
        if not use.any():
            continue
        np.testing.assert_allclose(mass[use],expected,rtol=1e-5,atol=0)
        selected += int(use.sum())
        xyz = np.column_stack([p[f"x_{i}"][sl][use] for i in (1,2,3)])
        assert ((xyz>=0)&(xyz<=1)).all()
        deposit(cic,index,lo,xyz,N)
    assert 0<cic.sum()<=selected*(1+1e-12)
    return cic,dict(accepted_dm=selected,excluded_dm=total-selected,
                    deposited_count=float(cic.sum()),max_count=float(cic.max()))


def measure(path, model, prior):
    run = path.parents[1]
    check_binary(run,model)
    state = json.loads((run/"summary.json").read_text())
    assert state["model"]==model and state["checkpoint_bytes"]==path.stat().st_size
    assert state["active_stars"]==state["sinks"]==state["cumulative_births"]==0
    cfg = fields(run/"effective.nml")
    q = model=="q"
    assert cfg["rar_early_gas_refine"]==cfg["cooling"]==".true."
    assert cfg["rar_composite_birth" if q else "rar_adaptive_birth"]==".true."
    assert cfg["ivar_refine"]==("0" if q else "18")
    assert not set(cfg).intersection(["cic_levelmax","dr_proper","nlevel_collapse","q_refine_holdback"])
    coeff = []
    for term in cfg["m_refine"].split(","):
        n,_,value = term.rpartition("*")
        coeff.extend([float(value.replace("d","e"))]*int(n or 1))
    assert coeff[4:12]==[8.]*8
    if not q:
        assert float(cfg["var_cut_refine"].replace("d","e"))==.5
        assert "RAR restored initial particle level           12" in (run/"rank_0.log").read_text()
    with h5py.File(path) as f:
        h = f["header"].attrs
        a,ob,om,h0,box,sph = [h[k].item() for k in ("aexp","omega_b","omega_m","h0","boxlen_ini","mass_sph")]
        assert [h[k].item() for k in ("levelmin","nlevelmax","rar_early_gas_level","rar_early_gas_cut")]==[8,20,20,.5]
        assert h["nstep_coarse"].item()==state["step"]==prior["step"]
        np.testing.assert_allclose(sph,ob/om/N**3,rtol=1e-6,atol=0)
        units = physical_units(path,a,box,h0,om)
        info = fields(path.with_name("info_"+path.stem[-5:]+".txt"),{"unit_d"})
        nunit = float(info["unit_d"].replace("d","e"))*X/MH
        np.testing.assert_allclose(nunit*ob/om,prior["nbar_cm3"],rtol=1e-6,atol=0)
        mass = sph*units.mass_msun
        result = dict(z=1/a-1,step=state["step"],gas_unit_msun=mass,criteria={})
        for lev in range(12,20):
            held = lev>12 and a<4**(1/3)*2.**(lev-20)
            factor = coeff[lev-8]
            result["criteria"][str(lev)] = dict(cooling_restricted=held,gas_only_msun=mass*factor,
                gas_only_nH_cm3=factor*sph*8**lev*nunit,cell_pc=units.box_kpc*1000/2**lev)
        result["birth_min_gas_msun"] = 2*float(cfg["m_star"])*mass
        result["birth_mass_nH_cm3"] = 2*float(cfg["m_star"])*sph*8**20*nunit
        result["birth_threshold_nH_cm3"] = prior["nism_cm3"]
        assert np.all(f["amr/level_12/son_flag"][:]==0)
        if q:
            assert h["qumond_initial_particle_level"].item()==12
            assert h["qumond_force_enabled"].item()==1 and not state["particles"]
            result["max_level_tag"] = 0.
            dm = None
        else:
            cut = float(cfg["mass_cut_refine"].replace("d","e"))
            dm,details = counts(f,cut,(1-ob/om)/N**3)
            result.update(details)
        gas = f["hydro/level_12"]
        size = len(gas["uold_1"])
        tagged = passed = 0
        highest = peak_gas = peak_dm = 0.
        for start in range(0,size,BLOCK):
            sl = slice(start,start+BLOCK)
            rho = gas["uold_1"][sl]
            assert np.isfinite(rho).all() and rho.min()>0
            use = gas["uold_19" if q else "uold_18"][sl]>.5*rho
            if q:
                tag = 128*gas["uold_18"][sl]/rho
                result["max_level_tag"] = max(result["max_level_tag"],float(tag.max()))
            if not use.any():
                continue
            tagged += int(use.sum())
            gas_count = rho[use]/(sph*N**3)
            particle = np.zeros_like(gas_count) if q else dm[sl][use]
            score = gas_count+particle
            passed += int(np.count_nonzero(score>=8))
            peak_gas = max(peak_gas,float(gas_count.max()))
            peak_dm = max(peak_dm,float(particle.max()))
            j = int(score.argmax())
            if score[j]>highest:
                highest = float(score[j])
                result.update(gas_at_max=float(gas_count[j]),dm_at_max=float(particle[j]),
                              row=int(start+np.flatnonzero(use)[j]))
        assert tagged>0 and tagged<=state["tagged_leaves"]
        result.update(tagged_l12=tagged,l12_cells=size,tagged_passing=passed,
                      max_score=highest,peak_gas=peak_gas,peak_dm=peak_dm,fraction=highest/8)
        return result


if __name__=="__main__":
    test()
    coverage = json.loads(Path("coverage.json").read_text())
    out = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,l,q = line.split()
        if stage not in ("extend","step621"):
            continue
        out[stage] = {}
        for model,path in (("q",q),("l",l)):
            if path=="q_only":
                continue
            row = measure(Path(path),model,coverage[stage][model])
            out[stage][model] = row
            print(stage,model,row,flush=True)
    Path("refine.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
