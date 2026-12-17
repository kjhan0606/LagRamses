"""Compare native QUMOND residuals and bounded force samples on the matched checkpoint."""
import json
from pathlib import Path
import re

import numpy as np
from check_qumond_cosmo_step import records


def read_arm(name):
    root = Path(name)
    log = (root / 'rank_0.log').read_text()
    for marker in ('Run completed','RAR_QUMOND_RESTART_CLOCK_V1','HDF5: streaming restore with saved Hilbert ownership'):
        if marker not in log:
            raise ValueError(f'{name}: missing native marker {marker}')
    fields = records(log,'RAR_QUMOND_PUBLICATION_V1',10)
    steps = records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
    if len(fields)<5 or len(steps)!=2 or np.any(fields[:,2]!=72_006_460):
        raise ValueError('Expected two steps on the original Group 434 mesh')
    if np.any(fields[:,5:7]>1.e-9) or np.any(abs(fields[:,7])>1.e-12):
        raise ValueError('Poisson residual or phantom-source integral invalid')
    np.testing.assert_allclose(steps[:,3],.085,rtol=0,atol=1.e-12)
    inventory = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',log)
    gas = records(inventory,'RAR_GLOBAL_INVENTORY_V1after_native_birth',33)
    if len(gas)!=2 or not np.isfinite(gas).all() or np.any(gas[:,3]<=0):
        raise ValueError('Invalid common-step gas inventory')
    samples=[]
    for rank in range(16):
        rows=records((root/f'rank_{rank}.log').read_text(),'RAR_QUMOND_GUESS_SAMPLE_V1',13)
        if len(rows)==0 or not np.isfinite(rows).all():
            raise ValueError(f'{name}: missing finite sampled field for rank {rank}')
        samples.append(rows)
    sample=np.concatenate(samples)
    seconds=float((root/'timing.txt').read_text().strip().split('=')[-1])
    guesses=records(log,'RAR_QUMOND_SECANT_GUESS_V1',4) if name=='secant' else np.empty((0,4))
    if name=='secant' and (len(guesses)==0 or not np.any(guesses[:,2:]>0)):
        raise ValueError('No positive secant extrapolation used')
    return fields,steps,gas,sample,seconds,guesses


def relative(first,second):
    return float(np.linalg.norm(first-second)/max(np.linalg.norm(first),np.finfo(float).tiny))


def main():
    base=read_arm('control')
    trial=read_arm('secant')
    np.testing.assert_array_equal(base[0][:,:3],trial[0][:,:3])
    np.testing.assert_array_equal(base[1][:,:4],trial[1][:,:4])
    np.testing.assert_array_equal(base[3][:,:7],trial[3][:,:7])
    # The two initial guesses solve the same equations. Compare at each physical
    # publication, including the repeated same-time stellar-source refresh.
    results=[]
    for row in base[0]:
        epoch,time=row[:2]
        indices=np.flatnonzero((base[3][:,0]==epoch)&np.isclose(base[3][:,2],time,rtol=0,atol=1e-11))
        if not len(indices):
            raise ValueError('Publication has no matching bounded sample')
        for generation in np.unique(base[3][indices,1]):
            take=indices[base[3][indices,1]==generation]
            if any(x['epoch']==int(epoch) and x['generation']==int(generation) for x in results):
                continue
            left,right=base[3][take],trial[3][take]
            results.append(dict(epoch=int(epoch),generation=int(generation),time=float(time),samples=len(take),
                                density_relative_rms=relative(left[:,7],right[:,7]),
                                newtonian_potential_relative_rms=relative(left[:,8],right[:,8]),
                                qumond_potential_relative_rms=relative(left[:,9],right[:,9]),
                                acceleration_relative_rms=relative(left[:,10:],right[:,10:])))
    report=dict(control_elapsed_seconds=base[4],secant_elapsed_seconds=trial[4],
                elapsed_ratio=trial[4]/base[4],control_iterations=base[0][:,3:5].astype(int).tolist(),
                secant_iterations=trial[0][:,3:5].astype(int).tolist(),secant_guess_ratios=trial[5].tolist(),
                control_max_residual=float(base[0][:,5:7].max()),secant_max_residual=float(trial[0][:,5:7].max()),
                final_gas_mass_relative_difference=relative(base[2][-1:,3],trial[2][-1:,3]),
                final_gas_energy_relative_difference=relative(base[2][-1:,7],trial[2][-1:,7]),
                samples=results)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
