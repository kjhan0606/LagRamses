"""Check radiative energy exchange in the fixed two-level gas comparison."""
import json
from math import fsum
from pathlib import Path
import sys

import numpy as np

from lcdm_g434_density_floor_summary import thermal_budget
from paired_dual_audit import phases
from paired_entropy import extract, measure, volumes
from paired_growth import load
from paired_harmonics import average, reconstruct
from paired_sonic import entropy


def audit(path, parent, branch, steps, dt):
    mesh = 6
    counts = {6: 258048, 7: 32768}
    log = (path/"run/run.log").read_text()
    state, _, _ = load(path, branch, steps, dt, base=mesh, targets=())
    assert log.count("RAR_QUMOND_FFT_PRECOND_V1") == steps+1
    history, entry = phases(log, steps, mesh)
    raw = np.fromfile(path/"run/gas_base.bin", "<f8").reshape(steps+1,4105)
    prior = np.fromfile(parent/"run/gas_base.bin", "<f8").reshape(-1,4105)
    np.testing.assert_array_equal(raw[0,:6], prior[0,:6])
    np.testing.assert_array_equal(raw[0,8:], prior[0,8:])
    np.testing.assert_allclose(raw[0,6:8],prior[0,6:8],rtol=1.e-8,atol=0.)
    np.testing.assert_allclose(raw[:,9:].mean(1),entry[:,:,0].sum(1),rtol=2.e-12)
    ledger = thermal_budget(log, levels=tuple(counts))
    rows = ledger["calls"]
    assert ledger["nonfinite_updates"] == 0
    indexed = {(r["step"], r["level"]): r for r in rows}
    assert len(indexed) == len(rows) and set(indexed) == {(i,l) for i in range(steps) for l in counts}
    commits = np.zeros((steps,2))
    for (i,l),r in indexed.items():
        assert r["leaf_updates"] == counts[l]
        np.testing.assert_allclose([r["aexp"],r["time_code"]],raw[i+1,1:3],atol=1.e-11,rtol=0.)
        commits[i,l-mesh] = r["committed_energy_code"]
    assert np.sum(np.abs(commits))>0.
    # Cooling acts after the Godunov update and before the next recorded
    # boundary. The composite kick preserves internal energy.
    step_internal = entry[1:,:,5].sum(1)-history[:,4,:,5].sum(1)
    begin = entry[0,:,5].sum()
    unexplained = np.max(abs(step_internal-commits.sum(1)))/begin
    if unexplained > 2.e-9:
        raise ValueError(f"Cooling ledger and step boundary disagree by {unexplained:.3g} of initial U")
    post = history[:,2,:,7]
    if post.min() <= 0.:
        raise ValueError("Nonpositive thermal energy after transport")
    cells = np.fromfile(path/"run/entropy.bin","<f8").reshape(-1,5)
    state["entropy"] = entropy(cells,steps,entry,base=mesh,ordered=True)
    first,last = extract(path/"run/entropy.bin",2**mesh,steps)
    seed = extract(parent/"run/entropy.bin",2**mesh,2)[0]
    np.testing.assert_array_equal(first[:,0],seed[:,0])
    np.testing.assert_allclose(first[:,1],seed[:,1],rtol=1.e-8,atol=0.)
    state["initial_pressure_max_relative_difference"] = float(np.max(abs(first[:,1]/seed[:,1]-1.)))
    w = volumes(2**mesh)
    state["endpoints"] = measure(np.column_stack((first,w)),np.column_stack((last,w)))
    assert state["max_abs_mass_drift"] <= 2.e-12 and state["min_T_over_mu"] > 0.
    initial,final = [reconstruct(cells[cells[:,0]==i],2**mesh) for i in (0,steps)]
    for idx,field in ((0,initial),(-1,final)):
        np.testing.assert_allclose(average(field,16).ravel(),raw[idx,9:],rtol=1.e-13,atol=0.)
    if steps>4:
        gate = path.parent/"gate"
        start = np.fromfile(gate/"run/gas_base.bin","<f8").reshape(-1,4105)
        np.testing.assert_array_equal(raw[:len(start)],start)
        np.testing.assert_array_equal(history[:len(start)-1],phases(
            (gate/"run/run.log").read_text(),len(start)-1,mesh)[0])
    with (path/"density.npz").open("xb") as f:
        np.savez_compressed(f,initial=initial,final=final,clock=raw[:,:4])
    state.update(cooling=dict(calls=len(rows),updates=ledger["leaf_updates"],
                    heating_cells=sum(r["heating_rhs_cells"] for r in rows),
                    cooling_cells=sum(r["cooling_rhs_cells"] for r in rows),
                    committed_erg=ledger["committed_energy_erg"],
                    sum_code_over_initial_U=fsum(commits.ravel())/begin,
                    max_boundary_error_over_initial_U=unexplained))
    print(json.dumps(state,allow_nan=False,indent=2))


if __name__=="__main__":
    path, parent, branch, steps, dt = sys.argv[1:]
    audit(Path(path),Path(parent),branch,int(steps),float(dt))
