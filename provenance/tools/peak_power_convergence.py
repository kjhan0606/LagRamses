"""Disentangle accelerated gas motion, acceleration amplitude and alignment on matched cells."""
import json
import sys
from pathlib import Path

import numpy as np
from peak_internal_power import control, fields, measure


def restrict(cube):
    # Mass-weight both peculiar velocity and acceleration. Discard subcell covariance.
    def average(x):
        return x.reshape(64,2,64,2,64,2,-1).mean((1,3,5))
    rho = cube[...,:1]
    coarse = average(rho)
    reduced = average(cube[...,1:]*rho)/coarse
    np.testing.assert_allclose(coarse.mean(),rho.mean(),rtol=1e-12)
    return np.concatenate((coarse,reduced),axis=-1)


def components(stats):
    v = stats["residual_rms_kms"]*1000
    g = stats["residual_rms_ms2"]
    power = stats["residual_W_kg"]
    assert v > 0 and g > 0 and abs(power) <= (1+1e-12)*v*g
    return np.array([v,g,power/(v*g),power])


def ratio(x,y):
    factors = x/y
    np.testing.assert_allclose(np.prod(factors[:3]),factors[3],rtol=1e-12,atol=0)
    return dict(zip(("velocity","acceleration","alignment","power"),factors))


control()
mode = sys.argv[1]
assert mode in ("space","time")
reference = json.loads(Path("reference.json").read_text())
series = {"13":(13,8),"14":(14,8)} if mode=="space" else {"13":(13,8),"half":(13,16)}
result = {}
for tag,(level,step) in series.items():
    for model in "qn":
        cube,epoch,dx = fields(model,1,step,level,model+tag)
        np.testing.assert_allclose(epoch,.01007596192292711,rtol=1e-10,atol=0)
        if tag=="13" and model=="q":
            scale = dx
        np.testing.assert_allclose(dx*2**(level-13),scale,rtol=1e-10,atol=0)
        if level==14:
            for width in (4,8,16,32,64,128):
                stats = measure(cube,width)
                for key,value in reference["branches"][model][str(width)].items():
                    np.testing.assert_allclose(stats[key],value,rtol=1e-10,atol=0)
            cube = restrict(cube)
        for w in (4,8,16,32,64):
            result.setdefault(w,{}).setdefault(tag,{})[model] = components(measure(cube,w))
        del cube
other = "14" if mode=="space" else "half"
for w,row in result.items():
    row["change"] = {m:ratio(row[other][m],row["13"][m]) for m in "qn"}
    for tag in series:
        branch = row[tag]
        branch["q_over_n"] = ratio(branch["q"],branch["n"])
        for m in "qn":
            branch[m] = branch[m].tolist()
print(json.dumps(dict(mode=mode,cell_kpc=scale,fields=["v_m_s","g_m_s2","cosine","power_W_kg"],
                      change=f"{other}/13",width_in_L13_cells=result),allow_nan=False,indent=2))
