"""Stage and check the first two-fluid update of the DDO 47 Group 973 pilot."""
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

from lcdm_g434_density_floor_summary import parse_record, summarize, thermal_budget
from lcdm_g434_metal_layout import FIELDS, LEVELS, stage, uniform_files, verify
from lcdm_g434_metal_pair import clocks, initial_particles
from lcdm_g434_startup_audit import step
from lcdm_g434_stellar_history import balance, census, interval
from lcdm_g434_trace_density import grid

RESULTS = Path(__file__).resolve().parents[1]/"results"
CONTROL = RESULTS/"lcdm_g434_stellar_start_1752536"
PILOT = RESULTS/"g973_ic_1757119"
FB = .04930169880390167/.3149999976158142
FRACTIONS = {1:0., 2:.76, 3:.24}


def deck():
    data = (CONTROL/"zoom/effective.nml").read_bytes()
    assert hashlib.sha256(data).hexdigest()=="14b4b74c21065d4e3e5c975f463d7b2aa60d2b445057fad99fce4f8f7eb34136"
    assert data.count(b"Group 434")==1 and data.startswith(b"! Group 434")
    return data.replace(b"Group 434",b"Group 973")


def check_inputs(source, *, create=False):
    gas = json.loads((PILOT/"gas_and_phase.json").read_text())
    modes = json.loads((PILOT/"density_velocity.json").read_text())
    assert gas["group"]==973 and gas["z"]==modes["z"]==99
    assert modes["positive_cross_power"] and modes["gas_zero_mode"]["consistent_with_zero"]
    folder = Path("zoom")
    if create:
        stage(folder,source)
        for level in LEVELS:
            uniform_files(folder/f"ic{level}",FRACTIONS)
        with (folder/"effective.nml").open("xb") as f:
            f.write(deck())
    assert (folder/"effective.nml").read_bytes()==deck()
    records = []
    previous = None
    for level, row in zip(LEVELS,gas["levels"],strict=True):
        dest = folder/f"ic{level}"
        uniform_files(dest,FRACTIONS,check=True)
        expected = set()
        header = None
        for name in FIELDS:
            path = dest/("ic_"+("pvar_00013" if name=="pvar_00001" else name))
            expected.add(path.name)
            assert path.is_symlink() and path.samefile(source/f"ics/level_{level:03d}"/("ic_"+name))
            with path.open("rb") as f:
                raw = f.read(56)
            if header is None:
                header = raw
            assert raw==header
            values, start = grid(path,99,level)
            assert np.isfinite(values).all()
            if name=="deltab":
                lo, hi = float(values.min()), float(values.max())
                assert -.9 < lo == row["minimum"] <= hi
        for slot in FRACTIONS:
            path = dest/f"ic_pvar_{slot:05d}"
            assert not path.is_symlink()
            expected.add(path.name)
        assert {p.name for p in dest.iterdir()}==expected
        assert row["level"]==level and row["dimensions"]==list(values.shape[::-1])
        stop = start + values.shape[::-1]
        assert not np.any(start%2) and not np.any(stop%2)
        if previous is None:
            assert np.all(start==0) and np.all(stop==256)
        else:
            assert np.all(start>=2*previous[0]) and np.all(stop<=2*previous[1])
        previous = start,stop
        records.append(dict(level=level,origin=start.tolist(),stop=stop.tolist(),min_delta=lo,max_delta=hi))
    return dict(levels=records,mean_delta=modes["gas_zero_mode"]["mean_delta"],
                start=str((folder/"effective.nml").resolve()),input_dir=str(source.resolve()),
                group=973,ic_job=1757119,solver_build=1752438,ssps_from=1752802)


def read_log(log):
    state = step(log,cooling=True,stellar=True)
    for token in ("Fine MG max iterations = 100","Abort on fine MG nonconvergence = T",
                  "Radiation transport selector: none","Stellar feedback mode: channel_resolved",
                  "Computing cooling model","[RAR_AMR_MAP] source=density"):
        assert token in log,token
    assert not re.search(r"RAR_STELLAR_(BIRTH|COMMIT)_V1|IC refinement map fixed:|neg=\s*[1-9]",log)
    mask, = re.findall(r"RAR_BIRTH_MASK slot=18 min_level=\s*(\d+)\s+cut=\s*(\S+)",log)
    assert mask[0]=="12" and float(mask[1])==.5
    verify(log,primordial=True,zero_metal=True)
    temperature, = re.findall(r"Starting with T/mu \(K\) =\s*(\S+)",log)
    assert 0<float(temperature)<math.inf
    paths = [f"ic{l}/ic_deltab" for l in LEVELS]
    paths += [f"ic{l}/ic_{field}" for top in LEVELS for l in range(top,7,-1)
             for field in ("deltab","velbx","velby","velbz")]
    paths += [f"ic{l}/ic_{field}{axis}" for l in LEVELS for field in ("posc","velc") for axis in "xyz"]
    assert re.findall(r"Reading file (ic\d+/ic_(?:deltab|(?:vel[bc]|posc)[xyz]))\s*$",log,re.M)==paths
    assert log.count("ic_tempb not found")==15
    assert log.count("Initial mesh structure")==log.count("Starting time integration")==1
    before,mesh = log.split("Initial mesh structure")
    entries = [(int(l),int(n)) for l,n in re.findall(r"Level\s+(\d+) has\s+(\d+) grids",
                mesh.partition("Starting time integration")[0]) if int(l)>=8]
    assert [l for l,n in entries]==list(LEVELS)
    grids = dict(entries)
    leaves = {l:8*grids[l]-grids.get(l+1,0) for l in LEVELS}
    assert min(leaves.values())>0 and sum(n*8**(12-l) for l,n in leaves.items())==8**12
    count = sum(leaves.values())
    ranks = initial_particles(before,count)
    assert max(ranks.values())<32000000 and sum(grids.values())+sum(8**l for l in range(7))<40000000
    report = summarize(log,expected_redshift=99)
    assert report["status"]=="detailed" and log.count("[RAR_IC_DENSITY]")==15
    assert len(re.findall(r"active_floored=\s*0\b",log))==15
    for row in report["levels"]:
        assert row["dfact"]==1 and math.isclose(row["floor"],.1*FB,rel_tol=2.e-6)
        assert row["minimum"]>row["floor"] and row["active_added_mass_code"]==0
    block, = census(log,1,expected_particles=count)
    final = block[-1]
    assert math.isclose(final[9]/final[3],.76,rel_tol=1.e-6)
    assert math.isclose(final[10]/final[3],.24,rel_tol=1.e-6)
    budget = thermal_budget(log,levels=range(8,14))
    assert budget and budget["nonfinite_updates"]==0 and all(c["step"]==0 for c in budget["calls"])
    records = [parse_record(line,("level",),("end","dt","seconds","endpoint_seconds"))
               for line in log.splitlines() if line.lstrip().startswith("[RAR_FRW_CLOCK]")]
    live = interval(budget["calls"],records,clocks(log),.01*(1-1.e-7))
    end = balance(block,budget["calls"],live,final)
    # A single synchronized epoch cannot give a mass drift.
    del end["relative_drift"]
    end.update(H=final[9],He=final[10],metals=final[8],mask=final[20],births=0)
    return dict(initial_particles=count,by_rank=ranks,by_level=leaves,initial_T_over_mu_K=float(temperature),
                initial_density=report,step=state,thermal=budget,after_cooling=end,
                proper_Myr=records[-1]["seconds"]/(365.25*86400*1.e6))


def compare(data,raw):
    # Bound the possible gas mass by replacing the refined part of the periodic base.
    low = high = raw["mean_delta"]
    for row,level in zip(data["initial_density"]["levels"],raw["levels"],strict=True):
        l = row["level"]
        assert l==level["level"]
        value = row["minimum"]/FB-1
        assert level["min_delta"]-2.e-6<=value<=level["max_delta"]+2.e-6
        used = data["by_level"][l]/8**l
        if l==8:
            assert abs(value-level["min_delta"])<=2.e-6
            low -= (1-used)*level["max_delta"]
            high -= (1-used)*level["min_delta"]
        else:
            low += used*level["min_delta"]
            high += used*level["max_delta"]
    lower,upper = FB*(1+low),FB*(1+high)
    assert lower<=data["after_cooling"]["gas"]<=upper
    return [lower,upper]


def regression():
    raw = gzip.decompress((CONTROL/"recheck_1752793/run.log.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest()=="c35945449303faa38e9d85cb4b28d8d8673497ca109fe513f76d42967e51dae7"
    log = raw.decode()
    check = read_log(log)
    assert check["initial_particles"]==75559226
    assert abs(check["after_cooling"]["redshift"]-89.24973834445795)<1.e-10
    for bad in ("WARN: Fine multigrid Poisson failed to converge","*** DIAG","RAR_STELLAR_BIRTH_V1"):
        try:
            read_log(log+"\n"+bad)
        except (AssertionError,ValueError):
            continue
        raise ValueError("Accepted "+bad)
    try:
        census(log,1,expected_particles=75559225)
    except ValueError:
        print("Control 1752536 and all rejection probes passed")
        return
    raise ValueError("Accepted a one-particle mismatch")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Preflight assertions must be enabled")
    op = sys.argv[1]
    if op=="stage":
        regression()
        out = check_inputs(Path(sys.argv[2]),create=True)
        name = "preflight.json"
    elif op=="check":
        assert check_inputs(Path(sys.argv[2]))==json.loads(Path("preflight.json").read_text())
        sys.exit(0)
    elif op=="audit":
        out = read_log(Path("zoom/run.log").read_text())
        out["initial_gas_bounds"] = compare(out,json.loads(Path("preflight.json").read_text()))
        name = "audit.json"
    else:
        raise ValueError(op)
    with open(name,"x") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")
