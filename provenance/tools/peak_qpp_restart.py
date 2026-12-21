"""Check the q_PP restart at every saved epoch using the native and disk inventories."""
import json
import math
from pathlib import Path
import re
import sys

import h5py
import numpy as np

half = sys.argv[1] == "p3-320-half"
later = half or sys.argv[1] == "p3-320"
if half:
    deck = Path("effective.nml").read_text()
    assert re.findall(r"(?m)^ *aexp_step_limit=(\S+) *$", deck) == ["0.00045"]
    assert "  nstepmax=620" in deck.splitlines()
segment = later or sys.argv[1] == "p3-160"
deep = segment or sys.argv[1] == "p3"
parent = json.loads(Path("parent.json" if deep else "../parent.json").read_text())
start = parent["steps"] if later else {"continuous": 9, "split": 10, "p3": 9, "p3-160": 9}[sys.argv[1]]
stop = 10 if deep else 11
cap = 22 if deep else 15
expected = {9: parent["epochs"][-1], 10: .010080, 11: .010084}
log = Path("rank_0.log").read_text()
for marker in ("HDF5: streaming restore with saved Hilbert ownership", "HDF5 AMR restore done.",
               "HDF5 hydro restore done.", "HDF5 poisson restore done.", "HDF5 particle restore done.",
               "FFTW3 CPU direct Poisson solver enabled", "FFT direct solve DONE",
               "STELLAR_SOURCE_RESTART_IDENTITY_PASS", "RAR_SINK_TREE_APPEND_REBUILD_V1",
               "RAR_FRW_CLOCK", "Run completed"):
    assert marker in log, marker
assert re.findall(r"RAR restored initial particle level\s+(\d+)", log) == ["14"]
assert "RAR_QUMOND_PUBLICATION_V1" not in log
if deep:
    assert re.search(r"RAR_EARLY_GAS_REFINE up to level\s+22\b", log)
    assert re.search(rf"RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1\s+8\s+{start}\b", log)
    assert parent["steps"] == start
else:
    assert "RAR_EARLY_GAS_REFINE" not in log
phases = ["before_agn", "after_agn", "before_stellar_transport", "after_stellar_transport",
          "before_cooling", "after_cooling"]
parts = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+", log)
if segment:
    stop = start + len(parts[1::2])//6
    assert start+1 < stop <= (620 if half else 440 if later else 200)
    expected[stop] = .01387312356273937 if later else .011699877790578905
    if later:
        assert 10 < start <= 200
        expected[start] = .011699877790578905
        assert math.isclose(parent["epochs"][-1],expected[start],rel_tol=1.e-10)
    else:
        probe = json.loads(Path("resume.json").read_text())["epochs"]["10"]
assert parts[1::2] == phases * (stop-start) + phases[:2], parts[1::2]
gas_errors = []
epochs = {}
for i, block in enumerate(parts[2::2]):
    r = list(map(float, block.split()[:33]))
    step = start + i//6
    assert len(r)==33 and all(map(math.isfinite,r)) and r[0]==step and r[2]==18
    assert r[22]==parent["total_cdm"] and not any(r[24:29]+r[30:])
    assert math.isclose(r[23],parent["cdm_mass"],rel_tol=1.e-8)
    gas_errors.append(abs(r[3]/parent["gas_mass"]-1))
    assert gas_errors[-1]<1.e-5 and r[7]>0 and r[8]==0 and 0<r[20]<r[3]
    np.testing.assert_allclose(np.array(r[9:11])/r[3],[.76,.24],rtol=1.e-5)
    if i%6==0:
        if segment and step>start:
            # The Friedmann integration interpolates the endpoint in the time table.
            bound = 1.00046 if half else 1.001
            assert epochs[step-1]["a"] < r[1] < epochs[step-1]["a"]*bound
            if step==start+1 and not later:
                np.testing.assert_allclose([r[1],r[3],r[20]], [probe["a"],probe["gas"],probe["tagged"]],rtol=1e-8,atol=0)
            if step==stop:
                assert math.isclose(r[1],expected[step],rel_tol=1e-10)
        elif deep and step == stop:
            # The free step has no matched output target.
            assert expected[start] < r[1] < expected[start]*1.001
        else:
            assert math.isclose(r[1],expected[step],rel_tol=1.e-10)
        epochs[step] = dict(a=r[1],gas=r[3],tagged=r[20],leaves=int(r[21]),cdm=int(r[22]))
calls = re.findall(r"\[RAR_COOLING_LEVEL\] level=\s*(\d+) step=\s*(\d+).*?nonfinite_cells=\s*(\d+)",log)
assert {int(s) for lev,s,n in calls if lev=="8"} == set(range(start,stop)) and not any(int(n) for l,s,n in calls)
restored = [float(x) for x in log.split("RAR_BIRTH_TRACER_RESTORED_V1")[1].split()[:3]]
for step, record in epochs.items():
    if deep and step != start and not (segment and step==stop):
        continue
    if later:
        num = "00002" if step == start else "00003"
    else:
        num = "00002" if segment and step==stop else f"{step-8:05d}"
    path = Path("output_"+num)/f"data_{num}.h5"
    assert (path.parent/"COMPLETE").read_text().strip()==num
    assert path.is_symlink() == (step==start)
    with h5py.File(path) as f:
        h = f["header"].attrs
        assert h["nstep_coarse"].item()==step and h["ncpu"].item()==8
        assert h["nlevelmax"].item()==cap
        if deep:
            assert h["rar_early_gas_level"].item()==22 and h["rar_early_gas_cut"].item()==.5
            if step==start:
                assert record["leaves"]==parent["leaves"]
            np.testing.assert_allclose(record["tagged"],parent["tag_mass"],rtol=1.e-8 if step==start else 1.e-5,atol=0)
        else:
            assert "rar_early_gas_level" not in h
        assert math.isclose(h["aexp"].item(),record["a"],rel_tol=1.e-10)
        assert math.isclose(h["mass_sph"].item(),h["omega_b"].item()/h["omega_m"].item()/8**14,rel_tol=1.e-7)
        masses = f["particles/mass"]
        assert masses.shape==(parent["total_cdm"],)
        total = 0.
        for pos in range(0,len(masses),524288):
            m = masses[pos:pos+524288]
            assert np.all(np.isfinite(m)&(m>0))
            total += m.sum(dtype=float)
        np.testing.assert_allclose(total,parent["cdm_mass"],rtol=1.e-7)
        record.update(cdm_mass=total,bytes=path.stat().st_size)
        if step==start or segment:
            total,lo,hi = 0.,np.inf,-np.inf
            if deep:
                count = 0
                gas_mass = 0.
                extrema = np.array([[np.inf, np.inf], [-np.inf, -np.inf]])
            for lev in range(8,cap+1):
                name = f"level_{lev}"
                if name not in f["hydro"]:
                    continue
                group=f["hydro"][name]
                flags=f["amr"][name]["son_flag"]
                for pos in range(0,len(flags),524288):
                    sl=slice(pos,pos+524288)
                    leaf=flags[sl]==0
                    if not leaf.any():
                        continue
                    gas=group["uold_1"][sl][leaf]
                    tagged=group["uold_18"][sl][leaf]
                    assert (gas>0).all() and np.isfinite(gas).all() and np.isfinite(tagged).all()
                    if deep:
                        px,py,pz,e = [group[f"uold_{j}"][sl][leaf] for j in (2,3,4,5)]
                        thermal = (e-.5*(px*px+py*py+pz*pz)/gas)/gas
                        assert np.isfinite(thermal).all() and np.all(thermal>0)
                        count += gas.size
                        gas_mass += gas.sum(dtype=float)/8**lev
                        extrema[0] = np.minimum(extrema[0],[gas.min(),thermal.min()])
                        extrema[1] = np.maximum(extrema[1],[gas.max(),thermal.max()])
                    frac=tagged/gas
                    lo=min(lo,frac.min())
                    hi=max(hi,frac.max())
                    total+=tagged.sum(dtype=float)/8**lev
            if step==start:
                np.testing.assert_allclose(restored,[total,lo,hi],rtol=1.e-8,atol=1.e-12)
                record.update(native_restore=restored)
            if segment:
                np.testing.assert_allclose(record["tagged"],total,rtol=1.e-8,atol=0)
            record.update(disk=[total,lo,hi])
            if deep:
                assert count == record["leaves"]
                np.testing.assert_allclose(gas_mass,record["gas"],rtol=1e-8,atol=0)
                record.update(minimum=extrema[0].tolist(),maximum=extrema[1].tolist())
report=dict(epochs=epochs,initial_level=14,cooling_calls=len(calls),max_gas_mass_drift=max(gas_errors))
if segment:
    report.update(steps=stop, checkpoint=epochs[stop], epochs=[row["a"] for row in epochs.values()],
                  total_cdm=parent["total_cdm"], cdm_mass=epochs[stop]["cdm_mass"],
                  gas_mass=epochs[stop]["gas"], tag_mass=epochs[stop]["tagged"], leaves=epochs[stop]["leaves"])
if half:
    growth = np.diff(report["epochs"])/np.array(report["epochs"][:-1])
    assert 0.00044 < np.median(growth) < 0.00046
    report.update(aexp_step_limit=0.00045, median_fractional_growth=float(np.median(growth)),
                  maximum_fractional_growth=float(growth.max()))
print(json.dumps(report,indent=2,allow_nan=False))
