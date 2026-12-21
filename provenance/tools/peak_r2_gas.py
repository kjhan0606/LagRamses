"""Compare gas in fixed parent cells at the start and first matched wide epoch."""
import json
from pathlib import Path
import re

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid
from ramses_snapshot_units import M_PER_KPC, physical_units

TARGET = .01007596192292711
FIELDS = Path("fields")
A_INITIAL = float(np.float32(.01))
N = 2048


def data(path):
    return json.loads(path.read_text())


def addresses():
    reg = data(FIELDS/"coverage.json")
    profile = data(FIELDS/"summary.json")["11"]
    assert reg["original_xyz"] == [15,226,88]
    centre = (np.array(reg["original_xyz"])+reg["shift_xyz"]) % 256
    offset = np.array(profile["start_xyz"])
    original = np.load(FIELDS/"origin_L11.npy",allow_pickle=False)
    assert original.dtype==bool and list(original.shape)==profile["shape_zyx"]
    # The auxiliary file is z,y,x. Work in global zero-based x,y,z below.
    xyz = np.column_stack(np.nonzero(original.T))+offset
    d2 = ((xyz//8-centre)**2).sum(1)
    for radius,n in ((2,33),(4,257),(12,7153)):
        assert np.count_nonzero(d2<=radius**2)==512*n
    assert len(xyz)==7153*512 and d2.max()==144
    index = np.full(original.shape[::-1],-1,dtype=np.int32)
    index[tuple((xyz-offset).T)] = np.arange(len(xyz))
    return index,offset,d2


def initial(b,index,offset):
    om = .0493017 if b=="q" else .315
    rows = []
    for name in ("deltab","velbx","velby","velbz","refmap"):
        field,lo = grid(Path(b)/"ic11"/("ic_"+name),99,11,box_mpc_h=100.,omega_m=om)
        np.testing.assert_array_equal(lo,offset)
        rows.append(field.T[index>=0].astype(float))
    assert (rows.pop()==1).all()
    x = np.array(rows)
    assert np.isfinite(x).all() and x[0].min()>-.9
    expected = data(FIELDS/"summary.json")["11"][b]["mean_density_over_cosmic"]
    np.testing.assert_allclose(1+x[0].mean(),expected,rtol=1.e-11)
    return x


def thermal(b,nstep):
    log = Path(b,"rank_0.log").read_text()
    times = re.findall(r"\[RAR_FRW_CLOCK\] level=(\d+) end=\s*(\S+) dt=\s*(\S+) seconds=\s*(\S+)",log)
    changes = re.findall(r"\[RAR_COOLING_LEVEL\] level=(\d+) step=(\d+) aexp=\s*(\S+) .*?leaf_updates=(\d+) .*?nonfinite_cells=0 heating_rhs_code=\s*(\S+) cooling_rhs_code=\s*(\S+) committed_energy_code=\s*(\S+)",log)
    lev,t,dt,seconds = np.array(times,float).T
    level,step,a,cells,heat,cool,applied = np.array(changes,float).T
    np.testing.assert_array_equal(level,lev)
    # The composite solver advances once after the requested output to commit it.
    total = nstep+int(b in ("q","n"))
    np.testing.assert_array_equal(np.unique(step),np.arange(total))
    diff = []
    duration = 0.
    loga = []
    for s in range(nstep):
        use = step==s
        assert sorted(level[use])==list(range(8,12))
        for values in (t,dt,seconds,a):
            assert np.isfinite(values[use]).all()
            np.testing.assert_allclose(values[use],values[use][0],rtol=1.e-12,atol=0)
        assert seconds[use][0]>0 and dt[use][0]>0 and (cells[use]>0).all()
        duration += seconds[use][0]
        loga.append(a[use][0])
        assert (heat[use]>0).all() and (cool[use]==0).all()
        np.testing.assert_allclose(applied[use],heat[use]-cool[use],rtol=1.e-7,atol=0)
        diff.append(float(applied[use].sum()/heat[use].sum()-1))
    assert np.all(np.diff(loga)>0)
    np.testing.assert_allclose(loga[-1],TARGET,rtol=1.e-10,atol=0)
    return dict(seconds=duration,steps=nstep,peak_relative_heating_error=max(map(abs,diff)))


def snapshot(b,index,offset,n):
    path = Path(b,"output_00001/data_00001.h5")
    assert b in ("q","l","n")
    q = b in ("q","n")
    run = data(Path(b,"summary.json"))
    gas_mass = run["gas_mass"][7] if q else run["gas_mass"]
    nstep = run["checkpoint_step"] if q else run["steps"]
    meta = thermal(b,nstep)
    selected = np.full((8,n),np.nan)
    seen = np.zeros(n,dtype=np.int32)
    mass = 0.
    leaves = 0
    lo,hi = np.full(2,np.inf),np.full(2,-np.inf)
    with h5py.File(path) as h:
        attr = lambda key: np.asarray(h["header"].attrs[key]).item()
        a = attr("aexp")
        np.testing.assert_allclose(a,TARGET,rtol=1.e-10,atol=0)
        assert attr("nstep_coarse")==nstep
        om = attr("omega_m")
        np.testing.assert_allclose(om,.0493017 if q else .315,rtol=1.e-6,atol=0)
        fb = 1. if q else .04930169880390167/om
        units = physical_units(path,a,attr("boxlen_ini"),attr("h0"),om)
        vunit = units.box_kpc*M_PER_KPC/units.time_seconds
        meta.update(a=a,dx_kpc=units.box_kpc/N,bytes=path.stat().st_size)
        for name in h["amr"]:
            if not name.startswith("level_"):
                continue
            level = int(name.split("_")[1])
            if level<8:
                continue
            amr = h["amr"][name]
            if "son_flag" not in amr or amr["son_flag"].size==0:
                continue
            gas = h["hydro"][name]
            flags = amr["son_flag"]
            if level==11:
                points = np.column_stack([amr[f"xg_{k}"][:] for k in (1,2,3)])
                grids = grid_parent_coordinates(points,level)
                assert len(grids)*8==flags.size
            for start in range(0,flags.size,262144):
                sl = slice(start,start+262144)
                leaf = flags[sl]==0
                if not leaf.any():
                    continue
                d,x,y,z,e = [gas[f"uold_{k}"][sl][leaf] for k in range(1,6)]
                assert d.min()>0
                temp = (e-.5*(x*x+y*y+z*z)/d)/d*(2./3.)*(100*vunit)**2*1.66e-24/1.38062e-16
                assert np.isfinite(temp).all() and temp.min()>0
                mass += d.sum()*8.**(-level)
                leaves += len(d)
                lo = np.minimum(lo,[d.min()/fb,temp.min()])
                hi = np.maximum(hi,[d.max()/fb,temp.max()])
                if level!=11:
                    continue
                ijk = (2*grids[start//8:sl.stop//8,None,:]+CHILD_BITS).reshape(-1,3)[leaf]-offset
                inside = np.flatnonzero(((ijk>=0)&(ijk<index.shape)).all(1))
                ix = index[tuple(ijk[inside].T)]
                chosen = inside[ix>=0]
                dest = ix[ix>=0]
                np.add.at(seen,dest,1)
                selected[0,dest] = d[chosen]/fb-1.
                for axis,u in enumerate([x,y,z]):
                    selected[axis+1,dest] = u[chosen]/d[chosen]*(vunit/1000.)
                    force = h["gravity"][name][f"f_{axis+1}"][sl][leaf]
                    selected[axis+4,dest] = force[chosen]*(vunit/units.time_seconds)
                selected[7,dest] = temp[chosen]
    assert np.all(seen==1) and np.isfinite(selected).all()
    np.testing.assert_allclose(mass,gas_mass,rtol=1.e-8,atol=0)
    if b=="n":
        assert leaves==run["newton_checkpoint"]["leaves"]==run["leaves"][7]
    else:
        assert leaves==(run["checkpoint"]["leaves"] if q else run["leaves"])
    meta.update(gas_mass=mass,leaves=leaves,box_density_over_mean=[lo[0],hi[0]],
                box_T_over_mu_K=[lo[1],hi[1]])
    return selected,meta


def centred(x):
    return x-x.mean(axis=1,keepdims=True)


def rms(x):
    return float(np.sqrt(np.sum(x*x)/x.shape[1]))


def contrast(x,y):
    u,v = centred(x),centred(y)
    return dict(q_rms=rms(u),lcdm_rms=rms(v),difference=rms(u-v),
                cosine=float(np.sum(u*v)/np.sqrt(np.sum(u*u)*np.sum(v*v))))


def evolution(q0,l0,q,l,scale):
    # An algebraic decomposition of the measured field difference.
    # No dynamical separation of gravity, gas pressure or transport.
    base = scale*centred(q0-l0)
    final = centred(q-l)
    delta = final-base
    cross = 2*np.sum(base*delta)/np.sum(final**2)
    np.testing.assert_allclose((rms(base)**2+rms(delta)**2)/rms(final)**2+cross,1.,rtol=1.e-12)
    return dict(initial=contrast(q0,l0),final=contrast(q,l),scale=scale,
                rms_change=rms(delta),change_to_final=rms(delta)/rms(final),
                cross_to_final_power=cross)


def control():
    x = np.arange(36.).reshape(3,12)
    t = evolution(x,2*x,.5*x+4,x-1,.5)
    assert t["rms_change"]==0 and t["final"]["cosine"]==1
    t = evolution(x,x,x,3*x,1.)
    assert t["change_to_final"]==1 and t["cross_to_final_power"]==0


def main():
    control()
    index,offset,d2 = addresses()
    report = dict(a_initial=A_INITIAL,a_target=TARGET,apertures={})
    q0,l0 = [initial(b,index,offset) for b in "ql"]
    q,report["q"] = snapshot("q",index,offset,len(d2))
    l,report["l"] = snapshot("l",index,offset,len(d2))
    np.testing.assert_allclose(report["q"]["dx_kpc"],report["l"]["dx_kpc"],rtol=1.e-7)
    report["duration_ratio"] = report["q"]["seconds"]/report["l"]["seconds"]
    for r in (2,4,12):
        use = d2<=r*r
        x,y,u,v = [a[:,use] for a in (q0,l0,q,l)]
        stats = dict(cells=int(use.sum()),delta=evolution(x[:1],y[:1],u[:1],v[:1],1.),
                     velocity_kms=evolution(x[1:],y[1:],u[1:4],v[1:4],A_INITIAL/TARGET),
                     acceleration_ms2=contrast(u[4:7],v[4:7]))
        for b,ini,now in (("q",x,u),("l",y,v)):
            stats[b]=dict(mean_initial_delta=ini[0].mean(),mean_final_delta=now[0].mean(),
                          mean_T_over_mu_K=np.average(now[7],weights=1+now[0]))
        report["apertures"][r]=stats
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
