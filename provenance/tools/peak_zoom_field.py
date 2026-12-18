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

if sys.argv[2:] in (['fixed'],['inner'],['split']):
    from peak_uniform_force import forces
    rhs = (delta-delta.mean())*(1.5*meta['omega_m']*meta['aexp']*meta['gas_mass_code'])
    gn,gq,en,eq = forces(rhs,1.2e-10/unit)
    def gradient(p):
        return np.array([(np.roll(p,1,i)-np.roll(p,-1,i))*n/2 for i in range(3)])
    assert np.linalg.norm(gn-gradient(gas))<1e-10*np.linalg.norm(gn)
    gl = gradient(total)
    report = {}
    for r in (2,4):
        off = np.indices((2*r+1,)*3).reshape(3,-1)-r
        off = off[:,(off**2).sum(axis=0)<=r*r]
        ix = (slice(None),)+tuple((centre[:,None]+off)%n)
        def local(x):
            y = x[ix]*unit
            return y-y.mean(axis=1,keepdims=True)
        b,l,q = map(local,(gn,gl,gq))
        def magnitude(x):
            return np.linalg.norm(x)/np.sqrt(x.shape[1])
        np.testing.assert_allclose([magnitude(b),magnitude(l)],rows[r]['gas_total_ms2'],atol=0,rtol=1e-10)
        scale = max(0.,(q*l).sum()/(l*l).sum())
        ratio = magnitude(q)/magnitude(l)
        cosine = (q*l).sum()/np.linalg.norm(q)/np.linalg.norm(l)
        residual = magnitude(q-scale*l)/magnitude(q)
        np.testing.assert_allclose(residual,np.sqrt(1-max(0.,cosine)**2),rtol=1e-10)
        report[r] = dict(gas=magnitude(b),lcdm=magnitude(l),qumond=magnitude(q),
                         ratio=ratio,cosine=cosine,scale=scale,residual=residual)
        if mode=='parent':
            pilot = list(csv.DictReader(open('pilot.tsv'),delimiter='\t'))
            i, = [i for i,row in enumerate(pilot) if row['sample_signs']==target['site']]
            old = np.load(f'pilot_{r}.npy',allow_pickle=False)[i]
            np.testing.assert_allclose([ratio,cosine],old[[1,3]],rtol=1e-8,atol=0)
    Path('fixed.json').write_text(json.dumps(dict(apertures=report,poisson_residuals=[en,eq]),
                                             allow_nan=False,indent=2)+'\n')
    if sys.argv[2:] in (['inner'],['split']):
        from peak_inner_increment import report_fields
        report_fields(centre,gl,gq,unit,mode,report,gn if sys.argv[2:]==['split'] else None)

if sys.argv[2:] == ['mesh']:
    from peak_mesh_response import analyse
    analyse(centre,unit,meta,delta,dm)
