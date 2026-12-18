"""Recover the MUSIC normalization from lagCAMB's own linear baryon power."""
import json
from pathlib import Path
import numpy as np
import camb

ref = json.loads(Path("reference.json").read_text())
out = {}
for b, om in (("l",.315),("q",.0493017)):
    h = .6736
    p = camb.CAMBparams()
    p.set_cosmology(H0=100*h, ombh2=.0493017*h**2, omch2=(om-.0493017)*h**2,
                    omk=0., tau=.0544, TCMB=2.7255, mnu=0., num_massive_neutrinos=0, nnu=3.046)
    p.InitPower.set_params(ns=.965, As=2.1e-9)
    assert p.InitPower.pivot_scalar == .05
    p.WantCls = False
    p.set_matter_power(redshifts=[99.,0.], kmax=2., k_per_logint=60, nonlinear=False)
    res = camb.get_results(p)
    k,z,power = res.get_linear_matter_power_spectrum(var1="delta_baryon",var2="delta_baryon",
                                                    hubble_units=True,k_hunit=True)
    assert z[-1]==99 and res.transfer_redshifts[0]==99
    td = res.get_matter_transfer_data().transfer_data[:,:,0].astype(float)
    np.testing.assert_allclose(td[0],k,rtol=2e-7,atol=0)
    use = (k>=.0628)&(k<=2.02)&(power[-1]>0)&(td[2]!=0)
    assert use.sum()>160
    amplitude = power[-1,use]/((2*np.pi)**3*k[use]**.965*td[2,use]**2)
    target = ref[b]["pnorm_at_reference_As"]
    np.testing.assert_allclose(amplitude,target,rtol=2e-6,atol=0)
    out[b] = dict(n=int(use.sum()), k_bounds=[k[use].min(),k[use].max()],
                  median= np.median(amplitude),max_relative_difference=max(abs(amplitude/target-1)),
                  music_over_camb_power=ref[b]["pnorm"]/np.median(amplitude))
Path("result.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
