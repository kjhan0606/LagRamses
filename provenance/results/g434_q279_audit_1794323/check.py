"""Check the archived synchronized endpoint and one real restart, separately."""
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path.cwd() / "tests"))
from check_qumond_cosmo_step import records

BASE = Path("/gpfs/kjhan/RAR_QUMOND")
ROOT = BASE / "runs/qumond_g434_sources_1765640"
AUDIT = BASE / "analysis/g434_recovery_audit_1781009"


def write(name, obj):
    Path(name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def close(a, b, atol=1.e-11, rtol=0.):
    np.testing.assert_allclose(a, b, atol=atol, rtol=rtol, equal_nan=False)


def inventory(text, tag):
    return records(re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", text),
                   "RAR_GLOBAL_INVENTORY_V1" + tag, 33)


def inspect(path, parent, idx):
    # Resolve the completed generation, never the trailing partial timestep.
    log = (parent / "rank_0.log").read_text()
    with h5py.File(path, "r") as f:
        attrs = f["header"].attrs
        def scalar(k):
            return np.asarray(attrs[k]).item()
        step = int(scalar("nstep_coarse"))
        a, t, proper = map(scalar, ("aexp", "time", "qumond_proper_time"))
        assert scalar("qumond_source_generation") == step == scalar("qumond_previous_step")+1
        assert scalar("qumond_sync_schema")==2 and scalar("qumond_force_enabled")==1
        assert scalar("ncpu")==16 and scalar("levelmin")==8 and scalar("nlevelmax")==13
        assert scalar("boxlen")==1 and scalar("ndim")==3 and scalar("nboundary")==0
        close(scalar("gamma"), 5/3)
        close(scalar("boxlen_ini"), 25, atol=1.e-4)
        assert 0 < a < .020 and np.isfinite([t, proper]).all()
        if idx != 5:
            meta = json.loads(Path("candidate.json").read_text())
            assert 195 < step <= 355 and path.stat().st_size == meta["bytes"]
            assert [step,a,t,proper]==[meta[k] for k in ("step","aexp","time","proper_time")]
        # son_flag=0 selects leaf cells. The 18-field build stores conserved
        # gas variables. T/mu uses the RAMSES cosmological velocity unit.
        fac = (scalar("gamma")-1)*(1.e7*scalar("boxlen_ini")/a)**2*1.6735575e-24/1.380649e-16
        count, vol, lo, hi, emin = 0, 0., np.inf, -np.inf, np.inf
        sums = np.zeros(18)
        for lev in range(8,14):
            name = f"level_{lev}"
            if name not in f["amr"]:
                assert name not in f["hydro"]
                continue
            flags = f["amr"][name]["son_flag"]
            data = [f["hydro"][name][f"uold_{k}"] for k in range(1,19)]
            assert all(d.shape==flags.shape for d in data)
            dv = 2.**(-3*lev)
            for start in range(0, len(flags), 262144):
                slab = slice(start, start+262144)
                son = flags[slab]
                assert np.isin(son,[0,1]).all()
                if not np.any(son==0):
                    continue
                u = np.array([d[slab][son==0] for d in data])
                assert np.isfinite(u).all() and np.all(u[0]>0) and np.min(u[5:])>=0
                e = u[4]-.5*np.sum(u[1:4]**2, axis=0)/u[0]
                temp = e/u[0]*fac
                assert np.isfinite(temp).all() and temp.min()>0
                count += e.size
                vol += e.size*dv
                sums += u.sum(axis=1)*dv
                lo,hi,emin = min(lo,temp.min()),max(hi,temp.max()),min(emin,e.min())
        assert vol==1. and count>0
    # Truncate only for parsing. A killed parent may have a partial record.
    matches = list(re.finditer(r"RAR_QUMOND_PUBLICATION_V1\s+"+str(step-1)+r"\s",log))
    assert matches
    match = matches[-1]
    prefix = log[:match.start()]
    field, = records(" ".join(log[match.start():].split()[:11]), "RAR_QUMOND_PUBLICATION_V1", 10)
    generations = re.findall(r"RAR_QUMOND_SOURCE_GENERATION_V1\s+(\d+)\s+(\S+)\s+(\d+)",prefix)
    assert int(generations[-1][0])==step-1 and int(generations[-1][2])==step
    close(float(generations[-1][1]), t)
    assert field[2]==count and max(abs(field[5:7]))<=1.e-9 and abs(field[7])<=1.e-12 and field[-1]>0
    close(field[1], t)
    birth = inventory(prefix,"after_native_birth")[-1]
    end = records(prefix, "RAR_QUMOND_EVOLVE_END_V1",5)[-1]
    sink = records(re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*","RAR_NATIVE_SINK_INVENTORY_V1",prefix),
                   "RAR_NATIVE_SINK_INVENTORY_V1after_creation",13)[-1]
    assert birth[0]==sink[0]==end[0]==step-1 and birth[2]==18 and not np.any(birth[[22,23,29,30,31]])
    close(birth[1], a)
    close(end[2], t)
    close(sums[0],birth[3],rtol=1.e-9)
    close(sums[5:],birth[8:21],atol=1.e-12,rtol=1.e-9)
    assert sink[2]==birth[32]
    result = dict(final_coarse_step=step,completed_steps=step-195,final_time=t,proper_time=proper,
                  final_scale_factor=a,leaves=count,final_leaves=count,rms_force=[field[-1]],
                  gas_mass=sums[0],stars=int(birth[24]),sinks=int(sink[2]),star_mass=birth[25],
                  sink_mass=birth[28],tracer=sums[-1],min_eint=emin,
                  checkpoint_T_over_mu_K=[lo,hi],index=idx)
    write("reference.json",result)
    return result


def prepare():
    c = json.loads(Path("candidate.json").read_text())
    assert c["status"]=="restart_candidate_not_restart_validated"
    assert c["target_reached"] is (c["aexp"]>=.020)
    p = Path(c["file"])
    assert p in [ROOT / f"output_{i:05}/data_{i:05}.h5" for i in (6,7)]
    marker = p.parent/"COMPLETE"
    assert marker.is_file() and str(marker)==c["complete_marker"]
    assert p.resolve()==p and p.is_file() and not marker.is_symlink()
    if c["target_reached"]:
        Path("SKIPPED").write_text("target_already_reached\n")
        return
    idx = int(p.stem[-5:])
    ref = inspect(p, ROOT, idx)
    deck = (ROOT/"effective.nml").read_text()
    for old,new in (("nrestart=5",f"nrestart={idx}"),("nstepmax=355",f"nstepmax={ref['final_coarse_step']+1}"),
                    ("aout=0.020","aout=1.1")):
        assert deck.count(" "+old+"\n")==1
        deck=deck.replace(" "+old+"\n"," "+new+"\n")
    Path("effective.nml").write_text(deck)
    Path(p.parent.name).mkdir()
    for item in (marker,p):
        Path(p.parent.name,item.name).symlink_to(item)
    Path("restart_id").write_text(f"{idx:05}\n")


def verify():
    ref = json.loads(Path("reference.json").read_text())
    result = json.loads(Path("summary.json").read_text())
    log = Path("rank_0.log").read_text()
    clock, = records(log,"RAR_QUMOND_RESTART_CLOCK_V1",3)
    start = ref["final_coarse_step"]
    close(clock,[start,ref["final_time"],ref["proper_time"]])
    assert result["completed_steps"]==1 and result["final_coarse_step"]==start+1
    assert len(result["timesteps"])==1 and 0<result["timesteps"][0]<=.085000000001
    assert "RAR_QUMOND_FFT_PRECOND_V1" in log and "AGN checkpoint ledger restored" in log
    assert set(re.findall(r"RAR_COMPOSITE_MODEL_V1\s+([TF])",log))=={"T"}
    gen = re.findall(r"RAR_QUMOND_SOURCE_GENERATION_V1\s+(\d+)\s+(\S+)\s+(\d+)",log)
    assert int(gen[0][2])==start and int(gen[-1][2])==start+1
    before, = inventory(log,"before_native_return")
    after, = inventory(log,"after_native_birth")
    assert before[24]==ref["stars"] and before[32]==ref["sinks"]
    close(before[[3,25,28]],[ref["gas_mass"],ref["star_mass"],ref["sink_mass"]],rtol=1.e-9)
    close(before[20],ref["tracer"],rtol=1.e-9)
    close(after[[3,25,28]].sum(),before[[3,25,28]].sum(),rtol=1.e-9)
    assert after[24]==result["stars"] and after[32]==result["sinks"]
    levels = {}
    for line in log.splitlines():
        if "[RAR_COOLING_LEVEL]" not in line:
            continue
        row = {k:float(v) for k,v in re.findall(r"(\w+)=\s*(\S+)",line)}
        lev = int(row["level"])
        assert np.isfinite(list(row.values())).all() and row["nonfinite_cells"]==0
        assert lev not in levels and 8<=lev<=13 and row["step"]==start
        close(row["aexp"],result["final_scale_factor"])
        assert row["leaf_updates"]>=row["heating_rhs_cells"]+row["cooling_rhs_cells"]>=0
        levels[lev]=row
    assert sum(v["leaf_updates"] for v in levels.values())==before[21]
    assert not re.search(r"neg_cells=\s*[1-9]",log)
    write("recovery.json",dict(status="one_synchronous_step_only",reference=ref,step=result,
          cooling=levels,placement=Path("placement.txt").read_text().splitlines(),
          limits="T/mu and raw leaf minima checked on the input checkpoint only. Cooling counters do not certify post-step cellwise positivity or individual stellar and sink histories."))


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        prepare()
    elif sys.argv[1]=="verify":
        verify()
    elif sys.argv[1]=="fixture":
        parent=BASE/"runs/qumond_g434_sources_1765639"
        inspect(parent/"output_00005/data_00005.h5",parent,5)
    else:
        raise ValueError("unsupported action")
