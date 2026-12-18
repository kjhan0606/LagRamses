"""Restrict to the periodic L8 grid. Measure local differential forces, not circular speeds."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.fft import rfftn, irfftn
from g434_matched_density import snapshot_density

mode = sys.argv[1]
target = json.loads(Path("target.json").read_text())
n = 256
centre = np.array(target["original_xyz"])
if mode == "zoom":
    centre = (centre + target["shift_xyz"]) % n
    np.testing.assert_array_equal((centre+.5)/n, target["shifted_box"])
elif mode != "parent":
    raise ValueError(mode)
with open("sites.tsv") as f:
    ref = {int(row["radius"]): row for row in csv.DictReader(f, delimiter="\t")
           if row["site"] == target["site"]}
assert set(ref) == {2,4} and target["site"] == "l_PP"
info = dict(tuple(x.strip() for x in line.split("=")) for line in Path("info.txt").read_text().splitlines()
            if line.count("=") == 1)
unit = float(info["unit_l"])/float(info["unit_t"])**2/100
delta, meta = snapshot_density(Path("data.h5"))
np.testing.assert_allclose([meta["aexp"],float(info["aexp"])], .02000715729523397, rtol=1e-10)
np.testing.assert_allclose([meta["omega_m"],meta["omega_b"],meta["h0"]],[.315,.0493017,67.36],rtol=1e-6)
assert np.isfinite(delta).all() and delta.min() > -1
dm = np.zeros_like(delta)
with h5py.File("data.h5") as f:
    p = f["particles"]
    count = len(p["mass"])
    assert count == (n**3 if mode == "parent" else 49970817)
    for i in range(0,count,262144):
        sl = slice(i,i+262144)
        mass = p["mass"][sl].astype(float)
        x = np.column_stack([p[f"x_{a}"][sl] for a in (1,2,3)])
        assert x.min() >= 0 and x.max() <= 1 and mass.min() > 0
        pos = x*n-.5
        base = np.floor(pos).astype(int)
        frac = pos-base
        for corner in np.ndindex(2,2,2):
            weights = np.where(corner,frac,1-frac).prod(axis=1)
            np.add.at(dm,tuple(((base+corner)%n).T),mass*weights)
dm_mass = float(dm.sum())
np.testing.assert_allclose(dm_mass,1-meta["gas_mass_code"],rtol=2e-6)
dm = dm*n**3-dm_mass
k = -4*n**2*np.sin(np.pi*np.arange(n)/n)**2
lap = k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1]
lap[0,0,0] = 1
def potential(source):
    rhs = (source-source.mean())*(1.5*meta["omega_m"]*meta["aexp"])
    spec = rfftn(rhs)/lap
    spec[0,0,0] = 0
    phi = irfftn(spec)
    rec = sum(np.roll(phi,1,i)+np.roll(phi,-1,i)-2*phi for i in range(3))*n**2
    assert np.linalg.norm(rec-rhs) < 1e-9*np.linalg.norm(rhs)
    return phi

gas = potential(delta*meta["gas_mass_code"])
total = gas+potential(dm)
rows = {}
for radius in (2,4):
    off = np.indices((2*radius+1,)*3).reshape(3,-1)-radius
    xyz = centre[:,None]+off[:,(off**2).sum(0)<=radius**2]
    def rms(phi):
        field = np.array([phi[tuple((xyz-e)%n)]-phi[tuple((xyz+e)%n)] for e in np.eye(3,dtype=int)[:, :, None]])
        field -= field.mean(axis=1,keepdims=True)
        return np.sqrt((field**2).sum(0).mean())*n*unit/2
    g = np.array([rms(gas),rms(total)])
    def read(model):
        return np.array([float(ref[radius][model+"_"+name+"_m_s2"]) for name in ("gas","total")])
    if mode == "parent":
        np.testing.assert_allclose(g,read("lcdm"),rtol=1e-8,atol=0)
    rows[radius] = dict(cells=xyz.shape[1], mean_gas_contrast=delta[tuple(xyz%n)].mean(),
                        gas_total_ms2=g.tolist(), ratio_to_lcdm_parent=(g/read("lcdm")).tolist(),
                        q_parent_over_lcdm=(read("q")/g).tolist())
print(json.dumps(dict(mode=mode, centre=centre.tolist(), metadata=meta, cdm_mass=dm_mass,
                      unit_ms2=unit, apertures=rows),allow_nan=False,indent=2))
