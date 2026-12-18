"""Compare the saved LCDM potential with gas and CIC particle forces at the QUMOND epoch."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.fft import rfftn, irfftn
from g434_matched_density import snapshot_density
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates
from peak_l13_matter import cic
from rar_zoom_source import CHILD

N = 256
def read(name):
    return json.loads(Path(name).read_text())

def units(name):
    d = dict(line.split("=") for line in Path(name).read_text().splitlines() if line.count("=")==1)
    values = {k.strip():v.strip() for k,v in d.items()}
    return np.array([float(values[k]) for k in ("aexp","H0","unit_l","unit_t")])

l,q = units("l.info"),units("q.info")
np.testing.assert_allclose(l,q,rtol=1e-10,atol=0)
epoch = read("l.json")
ref = read("q.json")
np.testing.assert_allclose([epoch["aexp"],ref["aexp"]],l[0],rtol=1e-10)
assert ref["source"]=="q" and abs(ref["relative_error"])<1e-6
gas,meta = snapshot_density(Path("data.h5"))
assert meta==epoch["saved"] and epoch["particles"]==epoch["leaves"]==N**3
np.testing.assert_allclose(gas[tuple(np.asarray(epoch["sites_xyz"]).T)],epoch["final"]["contrast"],atol=1e-14)
np.testing.assert_allclose([meta["omega_m"],meta["omega_b"]],[.315,.0493017],rtol=1e-6)
gas *= meta["gas_mass_code"]
dm = np.zeros_like(gas)
phi = np.full_like(gas,np.nan)
with h5py.File("data.h5") as h:
    p = h["particles"]
    assert len(p["mass"])==N**3
    for start in range(0,N**3,131072):
        s = slice(start,start+131072)
        m = p["mass"][s]
        np.testing.assert_allclose(m,epoch["cdm_mass"]/N**3,rtol=1e-8,atol=0)
        xyz = np.column_stack([p[f"x_{k}"][s] for k in (1,2,3)])
        assert np.isfinite(xyz).all() and xyz.min()>=0 and xyz.max()<=1
        cic(dm,xyz*N-.5)
    np.testing.assert_allclose(dm.mean(),1,atol=1e-13,rtol=0)
    dm = (dm-1)*epoch["cdm_mass"]
    group = h["amr/level_8"]
    for i in range(0,N**3//8,65536):
        centres = np.column_stack([group[f"xg_{k}"][i:i+65536] for k in (1,2,3)])
        idx = (2*grid_parent_coordinates(centres,8)[:,None,:]+CHILD).reshape(-1,3)
        phi[tuple(idx.T)] = h["gravity/level_8/phi"][8*i:8*(i+65536)]
assert np.isfinite(phi).all()
def grad(p):
    return np.array([(np.roll(p,1,i)-np.roll(p,-1,i))*N/2 for i in range(3)])
def rms(g):
    return np.sqrt(np.sum(g*g,axis=0).mean())
k = -4*N**2*np.sin(np.pi*np.arange(N)/N)**2
lap = k[:,None,None]+k[None,:,None]+k[None,None,:N//2+1]
lap[0,0,0] = 1
def solve(d):
    spec = rfftn(d)*(1.5*meta["omega_m"]*meta["aexp"])/lap
    spec[0,0,0] = 0
    return grad(irfftn(spec))
b = solve(gas)
t = b + solve(dm)
saved = grad(phi)
error = rms(t-saved)/rms(saved)
scale = l[2]/l[3]**2/100
print(json.dumps(dict(relative_field_error=error,gas=rms(b),total=rms(t),saved=rms(saved),
                      aexp=l[0],code_to_m_s2=scale,qumond_over_lcdm=ref["qumond"]/rms(t)),indent=2,allow_nan=False),flush=True)
with open("pilot.tsv") as f:
    sites = list(csv.DictReader(f,delimiter="\t"))
with open("q.tsv") as f:
    qs = {(r["site"],int(r["radius"])):r for r in csv.DictReader(f,delimiter="\t")}
assert len(qs)==12 and len(sites)==6
with open("sites.tsv","x") as f:
    w = csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow("site radius lcdm_gas_m_s2 lcdm_total_m_s2 q_gas_m_s2 q_total_m_s2 q_over_lcdm local_error".split())
    for site in sites:
        centre = np.array([int(site["i"+k]) for k in "xyz"])
        for radius in (2,4):
            key = site["sample_signs"],radius
            off = np.indices((2*radius+1,)*3).reshape(3,-1)-radius
            idx = (slice(None),)+tuple((centre[:,None]+off[:,(off**2).sum(axis=0)<=radius**2])%N)
            u,v,z = (g[idx]-g[idx].mean(axis=1,keepdims=True) for g in (b,t,saved))
            row = qs.pop(key)
            qg,qt = (float(row[k+"_relative"]) for k in ("n","q"))
            w.writerow([*key,rms(u)*scale,rms(v)*scale,qg*scale,qt*scale,qt/rms(v),rms(v-z)/rms(z)])
assert not qs
assert error<1e-5, "reconstructed LCDM force disagrees with native potential"
