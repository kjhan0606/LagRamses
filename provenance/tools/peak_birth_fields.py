"""Compare final gas and acceleration fields over the same physical volume."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates, verify_nested_mesh

RUNS = {40: 1791358, 80: 1791359, 160: 1791360}
N = 128
ROOT = Path("/gpfs/kjhan/RAR_QUMOND/runs")


def norm(a):
    return np.linalg.norm(a.ravel())


def load(mode, steps, *, job=None, birth_level=7):
    source = ROOT / f"peak_birth_release_{RUNS[steps] if job is None else job}"
    report = json.loads((source / "summary.json").read_text())[mode]
    if steps == 40:
        baseline = json.loads(Path("baseline.json").read_text())
        for key in ("a","gas","stars","sinks","star_mass","initial_force","final_leaves"):
            np.testing.assert_allclose(report[key],baseline[mode][key],rtol=1e-10,atol=1e-15)
    path = source/mode/"output_00001/data_00001.h5"
    fields = np.full((5,N,N,N),np.nan)
    depth = np.zeros((N,N,N),np.int8)
    leaf_count = 0
    with h5py.File(path) as f:
        def attr(k):
            return np.asarray(f["header"].attrs[k]).item()
        assert attr("qumond_source_mode")==127 and attr("qumond_birth_level")==birth_level
        assert attr("nstep_coarse")==steps==attr("qumond_source_generation")
        assert attr("qumond_force_enabled")==1
        for key in ("qumond_cloud_schema","qumond_cloud_kernel","qumond_cloud_units"):
            assert attr(key)==1
        for key in ("qumond_particle_cloud_width","qumond_sink_cloud_width"):
            assert attr(key)==1/64
        epoch=[attr(k) for k in ("aexp","time","qumond_proper_time","boxlen_ini","h0","omega_m","omega_b")]
        np.testing.assert_allclose(epoch[0],report["a"][-1],rtol=1e-12)
        np.testing.assert_allclose(epoch[-3:],[67.36,.0493017,.0493017],rtol=1e-6)
        stellar = f["particles/mass"][:][f["particles/identity"][:]>0]
        assert len(stellar)==report["stars"][-1]
        np.testing.assert_allclose(stellar.sum(),report["star_mass"],rtol=1e-11)
        for lev in range(3,report["finest"]+1):
            key = "level_"+str(lev)
            grid = f["amr"][key]
            if lev>3:
                verify_nested_mesh(f,lev)
            centres = np.column_stack([grid["xg_"+str(i)][:] for i in (1,2,3)])
            xyz = (2*grid_parent_coordinates(centres,lev)[:,None,:]+CHILD_BITS).reshape(-1,3)
            keep = grid["son_flag"][:]==0
            xyz = xyz[keep]
            leaf_count += len(xyz)
            side = N//(2**lev)
            rho,px,py,pz,energy = [f["hydro"][key]["uold_"+str(i)][:][keep] for i in range(1,6)]
            assert (rho>0).all()
            thermal = energy - .5*(px**2+py**2+pz**2)/rho
            assert (thermal>0).all()
            g = [f["gravity"][key]["f_"+str(i)][:][keep] for i in (1,2,3)]
            for pos, values in zip(xyz,np.column_stack([rho,thermal,*g]),strict=True):
                box = tuple(slice(i*side,(i+1)*side) for i in pos)
                assert not depth[box].any()
                depth[box]=lev
                fields[(slice(None),)+box]=values[:,None,None,None]
    assert leaf_count==report["final_leaves"] and depth.min()>=3 and np.isfinite(fields).all()
    np.testing.assert_allclose(fields[0].mean(),report["gas"][-1],rtol=1e-11)
    rms=norm(fields[2:])/np.sqrt(N**3)
    np.testing.assert_allclose(rms,report["final_force"],rtol=1e-10)
    data=dict(steps=steps,epoch=epoch,leaves=leaf_count,stars=len(stellar),
              star_mass=report["star_mass"],sinks=report["sinks"][-1],
              gas_mass=fields[0].mean(),thermal=fields[1].mean(),min_thermal=fields[1].min(),
              force_rms=rms,dump_bytes=path.stat().st_size,mass_error=report["mass_error"],
              residual=report["residual"],remap=report["remap"])
    return fields,depth,data


def compare(a,b,da,db,region):
    subset = (slice(None),)*3 if region=="box" else (slice(56,72),)*3
    u,v = a[(slice(None),)+subset],b[(slice(None),)+subset]
    same = da[subset]==db[subset]
    rows = {}
    for name,sl in (("g",slice(2,5)),("rho",slice(0,1)),("thermal",slice(1,2))):
        old,new=u[sl],v[sl]
        diff=old-new
        rows[name]=norm(diff)/norm(new)
        rows[name+"_same_level"]=norm(diff[:,same])/norm(new[:,same]) if same.any() and norm(new[:,same]) else None
    rows["different_level_fraction"]=float(1-same.mean())
    # Volume means on the common L5 lattice remove jumps at unmatched fine boundaries.
    def restrict(x):
        n=x.shape[-1]//4
        return x.reshape(3,n,4,n,4,n,4).mean(axis=(2,4,6))
    rows["g_L5"]=norm(restrict(u[2:]-v[2:]))/norm(restrict(v[2:]))
    return rows


def run(mode):
    fields,depths,stats = zip(*(load(mode,s) for s in RUNS),strict=True)
    for d in stats:
        np.testing.assert_allclose(d["epoch"],stats[0]["epoch"],rtol=1e-10,atol=1e-12)
    by_region = {}
    for region in ("box","central_eighth"):
        by_region[region]=[compare(fields[i],fields[i+1],depths[i],depths[i+1],region) for i in (0,1)]
    return dict(endpoints=stats,relative_errors=by_region)


if __name__ == "__main__":
    results={m:run(m) for m in ("held","early")}
    for a,b in zip(results["held"]["endpoints"],results["early"]["endpoints"],strict=True):
        np.testing.assert_allclose(a["epoch"],b["epoch"],rtol=1e-10,atol=1e-12)
    with open("comparison.csv","x") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(["mode","region","steps","finer_steps",*results["held"]["relative_errors"]["box"][0]])
        for mode,result in results.items():
            for region,pairs in result["relative_errors"].items():
                for steps,pair in zip((40,80),pairs,strict=True):
                    writer.writerow([mode,region,steps,steps*2,*pair.values()])
    print(json.dumps(results,indent=2,allow_nan=False))
