"""Propagate linear BIMOND matter modes using the common G451 noise realization."""
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bimond_shared_dust import SharedDust
from music_modes import decompose, read_periodic
from test_shared_matter import bind
from verify_music_modes import START, END, basis, units


def transfer(vector):
    # The linear operator is isotropic. Compute one transfer per |m|^2.
    wave = np.asarray(vector, dtype=np.int32)
    shell = int(wave @ wave)
    _, evolve = bind(os.environ["BIMOND_SHARED_LIB"])
    with mp.workdps(260):
        box, mass = units()
        k = 2*mp.pi*mp.sqrt(shell)/box
        model = SharedDust(mass, 0, k)
        common = basis(shell, False)
        relative = basis(shell, True)
        initial = common[0]+relative[0]
        final = common[1]+relative[1]
        exact = common[2]+relative[2]
        a = mp.mpf(START)
        projected = model.ordinary_volume_chart(a, [initial])
        sectors = [[-projected[m+"_count"][0]/(k*box), a*a*projected[m+"_dz_dtau"][0]/box]
                   for m in ("ordinary","twin")]
        # Construct the independent difference before converting either sector to binary64.
        mean = [(x+y)/2 for x,y in zip(*sectors,strict=True)]
        difference = [x-y for x,y in zip(*sectors,strict=True)]
        q = np.array([*mean, difference[0], -difference[1]],dtype=float)  # mobility = -1
        np.testing.assert_allclose(q[2:], [-initial[2]/float(k*box),initial[3]/float(box)],rtol=1e-13,atol=0)
        rounded = np.array(sectors,float)
        lost = (rounded[0] == rounded[1]).tolist()
        end_difference = np.array([-final[2]/float(k*box),final[3]/float(box)])
    if np.any(q[2:] == 0.) or not np.isfinite(q).all():
        raise ValueError("Initial relative mode lost")
    values = []
    for steps in (32768,65536,131072):
        state, amp = q.copy(), np.empty((2,3))
        status = evolve(float(START),float(END),float(mass),0.,float(box),32,wave,steps,state,amp)
        if status:
            raise ValueError(f"Shell {shell} returned {status}")
        values.append((steps,amp,abs(state[2:]/end_difference-1)))
    return shell, lost, relative[3], exact, values


def summarize(modes, tables):
    shells, index = np.unique(modes.shell,return_inverse=True)
    if not np.array_equal([t[0] for t in tables],shells):
        raise ValueError("Transfer and noise shells differ")
    lost = np.array([t[1] for t in tables])[index]
    weights = 2*modes.coefficient[:,None,None]
    # Complex harmonics carry the phase of the original G451 periodic noise.
    reference = weights*np.stack([t[3] for t in tables])[index]
    norm = np.linalg.norm(reference,axis=0)
    if not np.all(np.isfinite(norm) & (norm > 0)):
        raise ValueError("Empty reference channel")
    results = []
    for i,(steps,_,_) in enumerate(tables[0][4]):
        calc = weights*np.stack([t[4][i][1] for t in tables])[index]
        residual = np.linalg.norm(calc-reference,axis=0)/norm
        difference = np.max([t[4][i][2] for t in tables],axis=0)
        results.append(dict(steps=steps, relative_rms=residual.tolist(),
                            maximum_relative_error_in_difference=difference.tolist()))
    gain = [t[2] for t in tables]
    return dict(start=float(START), end=float(END), modes=len(index), shells=len(shells),
                normalization="common and relative endpoint responses each 1e-14 per unit noise",
                vacuum=0., fields=["displacement","code_drift","code_acceleration"],
                sectors=["ordinary","twin"], relative_log10_gain=[min(gain),max(gain)],
                indistinguishable_unit_transfer_in_binary64=dict(
                    displacement=int(lost[:,0].sum()), drift=int(lost[:,1].sum()),
                    both=int(lost.all(axis=1).sum())),
                results=results)


def main(path):
    modes = decompose(read_periodic(path,256),32,8)
    if len(modes.xyz)!=1054 or np.any(modes.coefficient==0.):
        raise ValueError("Expected all independent nonzero G451 harmonics")
    _, indices = np.unique(modes.shell,return_index=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        tables = list(pool.map(transfer,modes.xyz[indices]))
    summary = summarize(modes,tables)
    print(json.dumps(summary,indent=2,allow_nan=False),flush=True)
    errors = [max(np.max(r["relative_rms"]),max(r["maximum_relative_error_in_difference"]))
              for r in summary["results"]]
    if errors[-1] >= 1e-6 or any(fine >= .1*coarse for coarse,fine in zip(errors,errors[1:])):
        raise ArithmeticError("Insufficient temporal convergence")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
