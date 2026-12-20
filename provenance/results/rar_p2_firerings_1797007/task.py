"""Decompose J124531 spectra by intrinsic radius at fixed H I brightness."""
from pathlib import Path
import json
import sys
import numpy as np

sys.path.insert(0,".")
from fixed import ARCSEC,KPC,G,read,write,nfw
from bank import templates,ins

def load(name):
    return np.load(name+".npz",allow_pickle=False)

def stats(row,field,x):
    for suffix,value in zip(("16","50","84"),np.percentile(x,[16,50,84])):
        row[field+suffix] = value

name = "WALLABY J124531-003203"
prior = "constant_sfr_broad"
key = "5_"+prior
core,force,draw,ops = map(load,("centre","force","DR1-draws","operator"))
raw,ids,C = [core[k] for k in ("raw","100_ids","C")]
np.testing.assert_array_equal(ids,core["eligible"])
assert len(raw)==len(np.unique(raw))==2048 and np.all(np.diff(ids)>0)
assert len(ids)==1745 and (ids>=1536).sum()==428
ref = core["100"][:,:4,0,:]
r0,radius,view,light,slope,adj,dv = [
    ops[k+"5"] for k in ("radial","radius","view","intensity","slope","adj","dv")]
assert adj.shape==(3,len(view))
beam = np.median(radius/r0)
np.testing.assert_allclose(beam*r0,radius)
edges = np.minimum(np.floor(r0).astype(int),3)
assert set(edges)==set(range(4))
pieces = np.vstack([adj*(edges==j) for j in range(4)])
np.testing.assert_allclose(pieces.reshape(4,*adj.shape).sum(axis=0),adj)
order = json.loads(Path("DR1-contract.json").read_text())["candidate_order"]
prefix = f"candidate{order.index(name)}_{prior}_"
d,h,c = [draw[prefix+k][raw] for k in ("distance_mpc","halo_mass_msun","concentration")]
np.testing.assert_array_equal(d,core["distance"])
rng = np.random.default_rng(20261220)
sig = rng.choice(ins.SIGMAS,4096)[raw]
offset = rng.normal(0.,5.,4096)[raw]
np.testing.assert_array_equal(sig,core["sigma"])
half, = {float(r["half_width"]) for r in read("contributions")
         if r["name"]==name and r["policy"]=="cover"}
_,grid,tables = templates(float(dv),half)
models = ["QUMOND","NFW","m11i","m11e"]
profiles = [load(m) for m in models[2:]]
for src in profiles:
    assert src["radius"][0]<=.01 and src["radius"][-1]>=20.
    assert not src["coarse_count"][src["radius"]<=20].any()

def field(at,mesh):
    return [np.interp(at,np.r_[0.,force["radius"]],np.r_[0.,f])*KPC/1.e6
            for f in force[key+"_"+mesh]]

def vc2(r,b,q,slots):
    assert r.min()>=.01 and r.max()<=20.
    return np.stack([r*q,r*b+nfw(h[slots],c[slots],r)] +
                    [r*b+G*np.interp(r,p["radius"],p["dm_mass"])/r for p in profiles])

# Circular quantities have no pressure correction. The curves use
# physical kpc at the same angular radius for each paired distance.
test = ids[ids>=1536]
x = np.arange(1,25)/8
r = d[test,None]*x*beam*1.e3/ARCSEC
summary = []
for mesh in ("base","fine"):
    b,q = field(x,mesh)
    v2 = vc2(r,b,q,test)
    assert np.minimum(b,q).min()>0 and np.isfinite(v2).all() and v2.min()>0
    for j,m in enumerate(models):
        for k,u in enumerate(x):
            row = dict(mesh=mesh,model=m,beams=u,gbar=b[k]*1.e6/KPC,vbar_over_vQ=np.sqrt(b[k]/q[k]))
            stats(row,"kpc",r[:,k])
            stats(row,"vbar",np.sqrt(r[:,k]*b[k]))
            stats(row,"vc",np.sqrt(v2[j,:,k]))
            stats(row,"gtot",v2[j,:,k]/r[:,k]*1.e6/KPC)
            stats(row,"vc_minus_e",np.sqrt(v2[j,:,k])-np.sqrt(v2[3,:,k]))
            stats(row,"dex_minus_e",np.log10(v2[j,:,k]/v2[3,:,k]))
            summary.append(row)

# Partition the projected profiles *before* beam convolution. The rows
# of the adjoint already include the beam and the extraction weights.
b,q = field(r0,"fine")
parts = np.empty((len(ids),4,4,len(C)))
speed = np.empty((len(ids),4,4))
errors = []
for t,slot in enumerate(ids):
    r = d[slot]*radius*1.e3/ARCSEC
    keep = r>=.1
    anchor = np.argmin(np.where(keep,r,np.inf))
    a = vc2(r[None,:],b,q,[slot])[:,0,:]+sig[slot]**2*slope
    assert a[:,keep].min()>0.
    v = np.empty_like(a)
    v[:,keep] = np.sqrt(a[:,keep])
    v[:,~keep] = v[:,anchor,None]*(r[~keep]/r[anchor])
    for j in range(4):
        inside = edges==j
        speed[t,:,j] = np.average(v[:,inside],weights=light[inside],axis=1)
    los = v*view+offset[slot]
    assert abs(los).max()+6*sig[slot]+2*dv<=half
    j = np.floor((los-grid[0])/.125).astype(int)
    assert j.min()>=0 and j.max()+1<len(grid)
    table = tables[sig[slot]]
    z = table[j]+(table[j+1]-table[j])*((los-grid[j])/.125)[...,None]
    parts[t] = (pieces@z).reshape(4,4,len(C))
    errors.append(abs(parts[t].sum(axis=1)-ref[t]).max())
assert max(errors)<1.e-8,max(errors)
mask = ids>=1536
bands = []
for j in range(4):
    for a,m in enumerate(models):
        row = dict(band=j,model=m,light=light[edges==j].sum()/light.sum())
        stats(row,"vstream",speed[mask,a,j])
        stats(row,"vstream_minus_e",speed[mask,a,j]-speed[mask,3,j])
        bands.append(row)
write("bands",bands)
write("profile",summary)
write("verification",[dict(n=len(ids),test=len(test),beam=beam,max_error=max(errors),
                           rmax=r0.max(),n_inner=(r0<1).sum())])
np.savez_compressed("components.npz",ids=ids,C=C,parts=parts,d=d[ids],sig=sig[ids],models=models)
print("HALO_ANNULI_VERIFIED")
