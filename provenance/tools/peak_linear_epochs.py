"""Signed linear GR benchmarks in both parent backgrounds, evaluated at actual output epochs."""
import json
from pathlib import Path

import camb
import numpy as np
from scipy.interpolate import CubicSpline

norm = json.loads(Path("normalization.json").read_text())
h = norm["h"]
assert h == .6736 and norm["As"] == 2.1e-9 and norm["nspec"] == .965
clock = json.loads(Path("clock.json").read_text())
a = np.array([.01, clock[0]["aexp"], clock[2]["aexp"]])
redshifts = list(1/a - 1) + [0.]
indices = np.arange(32)**2
shells = np.unique(indices[:,None,None] + indices[None,:,None] + indices[None,None,:])
shells = shells[(shells>0)&(shells<32**2)]
k = np.sqrt(shells)*2*np.pi/100
records = dict(a=a, shell=shells, k=k)
report = {}

for tag, boost, sampling in (("base", 3, 256), ("fine", 5, 512)):
    for branch, om in (("l", .315), ("q", .0493017)):
        print(tag,branch,flush=True)
        p = camb.CAMBparams()
        p.set_cosmology(H0=100*h, ombh2=.0493017*h**2, omch2=(om-.0493017)*h**2,
                        omk=0., mnu=0., num_massive_neutrinos=0, nnu=3.046, tau=.0544, TCMB=2.7255)
        p.InitPower.set_params(ns=norm["nspec"], As=norm["As"])
        p.set_accuracy(AccuracyBoost=boost,lAccuracyBoost=10,lSampleBoost=5)
        p.Accuracy.IntTolBoost = 1.2
        p.WantCls = False
        p.set_matter_power(redshifts=redshifts, kmax=1.5, k_per_logint=sampling, nonlinear=False)
        res = camb.get_results(p)
        np.testing.assert_allclose(res.transfer_redshifts, redshifts, rtol=1e-12)
        assert res.Params.Transfer.high_precision and res.Params.Transfer.k_per_logint==sampling
        td = res.get_matter_transfer_data()
        x = td.q/h
        assert x[0] < k.min() and k.max() < x[-1] and np.all(np.diff(x)>0)
        factors = np.array([res.hubble_parameter(z) for z in redshifts[:-1]])*a/h
        np.testing.assert_allclose(factors[0],norm["factors"][branch]["H_km_s_Mpc"]/(100*h),rtol=1.e-8)
        label = tag+"_"+branch
        report[label] = dict(samples=len(x), aH_over_h=factors.tolist(),
                             k_bounds_h_Mpc=[x[0],x[-1]],boost=boost,k_per_logint=sampling)
        for name, field in (("delta","delta_baryon"),("compression","v_newtonian_baryon")):
            rows = []
            for i in range(len(a)):
                y = np.asarray(td.transfer_z(field,z_index=i),dtype=float)
                if name == "compression":
                    y *= factors[i]
                f = CubicSpline(np.log(x), y, bc_type="natural")
                rows.append(f(np.log(k)))
            records[label+"_"+name] = np.stack(rows)
            assert np.isfinite(rows).all()
np.savez("linear.npz",**records)
Path("summary.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")
