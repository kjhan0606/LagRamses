"""Mass- and radius-preserving smooth changes to DDO 154 H I, chosen without velocities."""
import json
from pathlib import Path

import numpy as np
from ddo154_gas_structure import (base, angles, source, sigma, field, moments, conversion)

# Work with the tabulated widths only as scales for a controlled perturbation.
err = base.table[:,11]*conversion
assert np.all((err>0)&(sigma>0))
# Preserve the exact area and radial moment of piecewise constant annuli.
# Keep the first two and last two bins unchanged, including the outer taper.
x = angles/15
W = np.array([2*x, ((x+.5)**3-(x-.5)**3)/3])
z = np.linspace(0.,1.,len(x)-2)
envelope = np.zeros_like(x)
envelope[1:-1] = np.sin(np.pi*z)**2
envelope[[-2,-1,0,1]] = 0.
basis = np.array([envelope*np.cos(k*np.pi*x/len(x)) for k in range(8)]).T
P = W@basis[:,:2]
directions = []
for v in basis[:,2:].T:
    u = v-basis[:,:2]@np.linalg.solve(P,W@v)
    u /= np.max(abs(u/err))
    np.testing.assert_allclose(W@u,0.,atol=1.e-12)
    directions.append(u)
assert np.linalg.matrix_rank(directions)==6
assert np.all(np.abs(directions)/err<1.000001)
profiles, results = [], []
# Scan on a 125 pc mesh. Use the same profiles for each thickness.
dx=1/512
Mw = moments(256,dx)
for k,d in enumerate(directions,2):
    for sign in (-1,1):
        change = sign*.25*d
        s = sigma+change
        np.testing.assert_allclose(W@s,W@sigma,rtol=1.e-12)
        np.testing.assert_array_equal(s[[0,1,-2,-1]],sigma[[0,1,-2,-1]])
        assert s.min()>0
        moved = W[0]@abs(change)/(2*(W[0]@sigma))
        for angle, v, dv, e in zip(angles,sigma,change,err,strict=True):
            profiles.append(dict(mode=k,sign=sign,angle=angle,sigma=v/conversion,delta=dv/conversion,width=e/conversion))
        print(k,sign,flush=True)
        for h in base.heights:
            cfg = dict(source,gas_exp_scaleheight_code=h/64)
            _, (b,q) = field(s,cfg,256,dx)
            for i,j in base.pairs:
                db = np.log10(b[j]/b[i])
                dv = np.sqrt(q[j]/base.scale[j])-np.sqrt(base.r[j]/base.r[i])*np.sqrt(q[i]/base.scale[i])
                results.append(dict(mode=k,sign=sign,h=h,inner=base.angles[i],outer=base.angles[j],moved=moved,
                             mass_shift=Mw[0]@change/(Mw[0]@sigma),moment_shift=Mw[1]@change/(Mw[1]@sigma),
                             offset=db,matched=int(abs(db)<=.05),dv=dv,dg=q[j]-q[i]))
                assert np.sign(dv)==np.sign(q[j]-q[i])
assert len(results)==48
base.write_csv("directions.csv",profiles)
base.write_csv("test.csv",results)
summary = {}
for h in base.heights:
    for i,j in base.pairs:
        r=[u for u in results if u["h"]==h and u["inner"]==base.angles[i]]
        sub=[u for u in r if u["matched"]]
        summary[str((h,int(base.angles[i])))]=dict(n=len(r), matched=len(sub), dv=base.span([u["dv"] for u in r]),
                   matched_dv=base.span([u["dv"] for u in sub]) if sub else None,
                   signed=[int(sum(u["dv"]<0 for u in group)) for group in [r,sub]],
                   max_grid_drift=max(max(abs(u["mass_shift"]),abs(u["moment_shift"])) for u in r))
Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("DDO154_HI_SHAPES_VERIFIED")
