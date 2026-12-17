"""Verify native one-interval restart or the HJM continuation snapshot."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from fdm_g434_hjm_parent import WAVE_FRACTION, field, verify_clock


def header(path):
    with h5py.File(path,'r') as data:
        attrs=data['header'].attrs
        return {key:float(attrs[key].item()) for key in ('aexp','time','omega_m','omega_b','nstep_coarse','levelmin')}


def verify(representation,parent,target=None,snapshot=None):
    hd=header(parent)
    level=int(hd['levelmin'])
    steps=int(hd['nstep_coarse'])
    expected_level = {'hjm': 8, 'hjm9': 9, 'wave': 9}[representation]
    native_representation = 'hjm' if representation == 'hjm9' else representation
    if level != expected_level or steps != 21:
        raise ValueError('Expected the registered z95 checkpoint')
    np.testing.assert_allclose([hd['aexp'],hd['omega_m'],hd['omega_b']],[1/96,.315,.0493017],rtol=2e-7)
    log=Path('run.log').read_text(errors='replace')
    final=header(snapshot) if snapshot else None
    count=int(final['nstep_coarse'])-steps if final else 1
    report=verify_clock(log,count,start=steps,levelmin=level,representation=native_representation)
    first=next(row for row in log.splitlines() if 'RAR_FDM_CLOCK_V1' in row)
    begin=float(first.split('RAR_FDM_CLOCK_V1',1)[1].split()[5])
    np.testing.assert_allclose(begin,hd['time'],atol=1.e-12,rtol=1.e-12)
    report['initial_header']=hd
    if final:
        np.testing.assert_allclose([final['aexp'],final['omega_m'],final['omega_b']],
                                   [target,hd['omega_m'],hd['omega_b']],rtol=1.e-10)
        report['final_header']=final
        if native_representation == 'hjm':
            mesh = 2**level
            values=field(snapshot,('psi_re','psi_im'),mesh)
            gas=field(snapshot,('uold_1',),mesh,group='hydro')[0]
            rho,action=values
            if min(rho.min(),gas.min())<=0 or not np.isfinite(action).all():
                raise ValueError('Invalid parent density or action')
            np.testing.assert_allclose([rho.mean(),gas.mean()],[WAVE_FRACTION,1-WAVE_FRACTION],rtol=1.e-6)
            amplitude=np.sqrt(rho)
            lap=sum(np.roll(amplitude,1,axis=i)+np.roll(amplitude,-1,axis=i)-2*amplitude for i in range(3))
            cq=abs(lap/amplitude)
            report.update(min_dark_density=float(rho.min()),max_dark_density=float(rho.max()),
                          gas_contrast_rms=float(np.std(gas)/gas.mean()),fdm_contrast_rms=float(np.std(rho)/rho.mean()),
                          hjm_cq_max=float(cq.max()),volume_fraction_cq_over_0_03=float(np.mean(cq>.03)),
                          volume_fraction_cq_over_0_5=float(np.mean(cq>.5)))
    return report


if __name__=='__main__':
    mode,representation=sys.argv[1:3]
    args=sys.argv[3:]
    if mode=='gate' and len(args)==1:
        report=verify(representation,Path(args[0]))
    elif mode=='target' and len(args)==3:
        report=verify(representation,Path(args[0]),float(args[1]),Path(args[2]))
    else:
        raise ValueError('Expected gate or target arguments')
    print(json.dumps(report,indent=2,allow_nan=False))
