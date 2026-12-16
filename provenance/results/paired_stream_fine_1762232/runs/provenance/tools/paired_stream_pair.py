"""Check both stages and the common gas initial field for each Riemann solver."""
from pathlib import Path
import sys
import json
import numpy as np
from paired_fft_verify import publication
from paired_dual_audit import phases, budget
from paired_growth import load
from paired_sonic import entropy
from paired_harmonics import reconstruct, average
from paired_entropy import extract, volumes, measure, localize


def verify(folder, parent, branch, n, base):
    size = 2**base
    assert base in (6, 7) and n in (2, 68) and branch in ("qumond", "newtonian")
    log = (folder/"run/run.log").read_text()
    assert log.count("RAR_QUMOND_FFT_PRECOND_V1") == n+1
    state, _, _ = load(folder, branch, n, .02, base=base, targets=() if n==2 else (48., 47.))
    history, entry = phases(log, n, base)
    state.update(budget(history, entry)[0])
    assert state["first_precommit_nonpositive_update"] is None
    assert abs(state["commit_dU_over_U0"]) < 1.e-8
    cells = np.fromfile(folder/"run/entropy.bin", "<f8").reshape(-1, 5)
    state.update(entropy(cells, n, entry, base=base, ordered=True))
    if state["max_abs_mass_drift"] > 2.e-12 or state["min_T_over_mu"] <= 0:
        raise ValueError("Gas mass or thermal state")
    old = parent/branch
    pub = publication(folder)
    reference = publication(old)[:n+1]
    np.testing.assert_array_equal(pub[:, :3], reference[:, :3])
    assert np.all(pub[:, 3] > 0) and np.all((pub[:, 4] > 0) == (branch=="qumond"))
    np.testing.assert_allclose(pub[0,9], reference[0,9], rtol=1.e-6, atol=0.)
    clock = np.fromfile(folder/"run/gas_base.bin", "<f8").reshape(n+1, 4105)
    prior = np.fromfile(old/"run/gas_base.bin", "<f8").reshape(69, 4105)
    np.testing.assert_array_equal(clock[:, :4], prior[:n+1, :4])
    np.testing.assert_array_equal(clock[0], prior[0])
    first, last = extract(folder/"run/entropy.bin",size,n)
    np.testing.assert_array_equal(first, extract(old/"run/entropy.bin",size,68)[0])
    a, b = [np.column_stack((d, volumes(size))) for d in (first,last)]
    state["thermal"] = dict(**measure(a,b), **localize(a,b,size))
    np.testing.assert_allclose(state["thermal"]["U_over_U0"], state["final_U_over_U0"], rtol=3.e-12)
    initial, final = [reconstruct(cells[cells[:,0]==i],size) for i in (0,n)]
    for i, field in ((0,initial),(n,final)):
        np.testing.assert_allclose(average(field,16).ravel(),clock[i,9:],rtol=1.e-13,atol=0.)
    if n == 68:
        gate = folder.parent/"n2/run"
        np.testing.assert_array_equal(clock[:3], np.fromfile(gate/"gas_base.bin","<f8").reshape(3,4105))
        np.testing.assert_array_equal(history[:2], phases((gate/"run.log").read_text(),2,base)[0])
        np.savez_compressed(folder/"density.npz", initial=initial, final=final, clock=clock[:,:4],
                            begin=first, end=last, history=history, finish=entry[-1])
    state.update(iterations=pub[:,3:5].sum(0).tolist(),
                 peak_phantom_imbalance=float(abs(pub[:,7]).max()))
    print(json.dumps(state,allow_nan=False,indent=2))


if __name__ == "__main__":
    path, root, gas, count, level = sys.argv[1:]
    verify(Path(path), Path(root), gas, int(count), int(level))
