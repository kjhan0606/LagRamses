"""Compare the two z=49 cooling refinement schedules on the same 19-field fixture."""
import json
import math
import re
import sys
from pathlib import Path

steps = int(sys.argv[1]) if len(sys.argv)>1 else 8
assert steps in (8,40,80,160)
minimum = int(sys.argv[2]) if len(sys.argv)>2 else 7
assert minimum in (6,7)
scheme = sys.argv[3] if len(sys.argv)>3 else "global"
assert scheme in ("global", "tagged")


def rows(log, tag, size):
    data = []
    for tail in log.split("RAR_"+tag+"_V1")[1:]:
        row = [float(v) for v in tail.split(None,size)[:size]]
        assert len(row)==size and all(map(math.isfinite,row))
        data.append(row)
    return data


def audit(folder):
    logs = [(Path(folder)/f"rank_{i}.log").read_text() for i in range(4)]
    log = logs[0]
    tagged = scheme == "tagged" and folder == "early"
    assert ("RAR_EARLY_GAS_REFINE" in log) == tagged
    assert re.search(rf"RAR_BIRTH_MASK slot=19 min_level=\s*{minimum}\s+cut=\s*0\.500",log)
    assert "RAR_QUMOND_FFT_PRECOND_V1" in log and "FFTW3 CPU direct Poisson solver enabled" in log
    assert log.count("IC/namelist omega_b consistent:") >= 3
    assert "Run completed" in log
    initial, rest = log.split("Initial mesh structure",1)[1].split("Starting time integration",1)
    def levels(s):
        return {int(k) for k,v in re.findall(r"Level\s+(\d+) has\s+(\d+) grids",s) if int(v)}
    assert max(levels(initial))==5
    finest = max(levels(rest))
    assert finest <= 7
    for model in ("PARTICLE","SINK"):
        widths = re.findall("RAR_NATIVE_"+model+r"_MODEL_V1\s+\d+\s+(?:baryon\s+)?(\S+)",log)
        assert widths and all(float(w)==1/64 for w in widths)
    def inventory(phase):
        pattern = "RAR_GLOBAL_INVENTORY_V1"
        s = re.sub(pattern+r"\s*"+phase,"RAR_SELECTED_V1",log)
        x = rows(s,"SELECTED",34)
        assert [r[0] for r in x]==list(range(steps))
        assert all(r[2]==19 and r[3]>0 and .02<=r[1]<.03 for r in x)
        return x
    start = inventory("before_native_return")
    end = inventory("after_native_birth")
    stars = [r for s in logs for r in rows(s,"STELLAR_BIRTH",13)]
    seeds = rows(log,"SEQUENTIAL_SITE",7)
    assert all(minimum <= r[1] <= finest for r in stars+seeds)
    sites = [r for s in logs for r in rows(s,"SINK_SITE",17)]
    assert all(r[7] > .1 and r[5] == int(max(r[8:11]) > 20.) for r in sites)
    selection = {}
    for level in range(minimum,finest+1):
        cells = [r for r in sites if r[2]==level]
        created = [r for r in stars if r[1]==level]
        selection[level] = dict(stars=len(created), birth_mass=sum(r[6] for r in created),
            first=min((int(r[0]) for r in created),default=None),
            dense_oct_samples=len(cells), multiple=sum(r[4]>1 for r in cells),
            max_component_kms=max((max(r[8:11]) for r in cells),default=None),
            eligible_oct_samples=sum(int(r[5]) for r in cells))
    assert all(math.isclose(r[6],r[5]*(r[7]-r[8]),rel_tol=1e-9) and r[6]>0 for r in stars)
    accretion = [r for s in logs for r in rows(s,"NATIVE_SINK_ACCRETION",52)]
    drift = []
    def mass(r):
        return r[3]+r[26]+r[29]
    for i,r in enumerate(end):
        radiated = sum(a[7]-a[8] for a in accretion if a[0]<=i)
        drift.append(abs(mass(r)+radiated-mass(start[0])))
        assert sum(b[0]<=i for b in seeds)==r[33]
        assert sum(b[0]<=i for b in stars)==r[25]
    regrid = rows(log,"QUMOND_REGRID_INVENTORY",21)
    pub = rows(log,"QUMOND_PUBLICATION",10)
    residual = max(abs(x) for r in pub for x in r[5:7])
    remap = max(abs(x) for r in regrid for x in r[2:])
    assert pub[-1][0]==steps-1 and max(abs(r[7]) for r in pub)<1e-12
    evolution=rows(log,"QUMOND_EVOLVE_END",5)
    assert [r[0] for r in evolution]==list(range(steps))
    assert all(math.isclose(r[3],.4/steps,rel_tol=1e-10) for r in evolution)
    assert math.isclose(evolution[-1][2]-evolution[0][1],.4,abs_tol=1e-10)
    assert residual<=1e-9 and remap<1e-11 and max(drift)<2e-11
    mesh = {}
    if steps>8:
        import h5py
        dump=Path(folder)/"output_00001/data_00001.h5"
        with h5py.File(dump) as f:
            hdr=f["header"].attrs
            for name, expected in (("rar_early_gas_level",minimum),("rar_early_gas_cut",.5)):
                assert (name in hdr) == tagged
                if tagged:
                    assert hdr[name].item() == expected
            for level in range(3,finest+1):
                leaf = f[f"amr/level_{level}/son_flag"][:] == 0
                fields = f[f"hydro/level_{level}"]
                inside = fields["uold_19"][:] > .5*fields["uold_1"][:]
                mesh[level] = dict(leaves=int(leaf.sum()),exterior=int((leaf & ~inside).sum()))
            assert sum(v["leaves"] for v in mesh.values()) == pub[-1][2]
            assert hdr["nstep_coarse"].item()==hdr["qumond_source_generation"].item()==steps
            assert hdr["qumond_source_mode"].item()==127
            assert math.isclose(hdr["aexp"].item(),end[-1][1],rel_tol=1e-12)
            assert (f["particles/identity"][:]>0).sum()==end[-1][25]
            assert f["sinks"].attrs["nsink"].item()==end[-1][33]
    return dict(finest=finest,selection=selection,mesh=mesh,stars=[int(r[25]) for r in end],sinks=[int(r[33]) for r in end],
                final_force=pub[-1][-1],dump_bytes=dump.stat().st_size if steps>8 else 0,
                seeds=seeds,a=[r[1] for r in end],gas=[r[3] for r in end],star_mass=end[-1][26],
                initial_force=pub[0][-1],initial_leaves=pub[0][2],final_leaves=pub[-1][2],
                residual=residual,remap=remap,mass_error=max(drift),regrids=len(regrid))


held,early = map(audit,("held","early"))
assert held["finest"]==6
if minimum==7:
    assert not any(held["stars"]+held["sinks"])
assert early["finest"]==7
assert held["initial_leaves"]==early["initial_leaves"]
assert held["a"]==early["a"]
assert math.isclose(held["initial_force"],early["initial_force"],rel_tol=1e-9)
print(json.dumps(dict(held=held,early=early),indent=2,allow_nan=False))
