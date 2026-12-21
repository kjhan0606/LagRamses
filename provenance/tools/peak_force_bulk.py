"""Measure the Newtonian vector means and inward projections throughout the box."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn
from peak_z9_flow import read_mesh, N
from peak_z9_peaks import sphere
from ramses_snapshot_units import M_PER_KPC, physical_units


def gravity(model):
    root = Path(model)
    info = json.loads((root/"summary.json").read_text())["saved"]
    mesh, _ = read_mesh(model, epoch)
    rho = mesh[...,0].copy()
    del mesh
    a, om = info["aexp"], info["omega_m"]
    u = physical_units(root/"output_00001/data_00001.h5",a,info["boxlen_ini"],info["h0"],om)
    unit = u.box_kpc*M_PER_KPC/u.time_seconds**2*1.e12
    source = (rho-rho.mean())*(1.5*om*a*info["gas_mass_code"]*unit)
    k = np.arange(N)
    lap = -4*N**2*np.sin(np.pi*k/N)**2
    den = lap[:,None,None]+lap[None,:,None]+lap[None,None,:N//2+1]
    den[0,0,0] = 1.
    phi = rfftn(source)/den
    phi[0,0,0] = 0.
    g = -1j*N*np.sin(2*np.pi*k/N)
    g[N//2] = 0.
    return [phi*f for f in (g[:,None,None],g[None,:,None],g[None,None,:N//2+1])]


def aperture(spec, radius):
    dx = sphere(radius)
    scale = np.sqrt((dx*dx).sum(1).mean())
    def filt(values):
        kernel = np.zeros((N,)*3)
        kernel[tuple((-dx%N).T)] = values/len(dx)
        return rfftn(kernel)
    smooth = filt(1.)
    norm = np.zeros((N,)*3)
    inward = np.zeros_like(smooth)
    for j,f in enumerate(spec):
        norm += irfftn(f*smooth)**2
        inward += f*filt(-dx[:,j]/scale)
    return np.sqrt(norm), irfftn(inward)


def report(mask):
    selected = ratios[mask]
    assert np.isfinite(selected).all() and len(selected)
    both = (selected>0).all(axis=1)
    return dict(n=len(selected), both=int(both.sum()), close=int((abs(selected)<=.1).all(1).sum()),
                ratio_percentiles=(10**np.percentile(selected,[0,10,50,90,100],axis=0)).tolist())


mode, = sys.argv[1:]
prior = json.loads(Path("prior.json").read_text())
assert mode == prior["mode"]
epoch = prior["epoch"]
with np.load("matches.npz", allow_pickle=False) as data:
    pos, v = data["xyz"], data["values"]
if mode == "late":
    previous = np.load("vectors.npz", allow_pickle=False)
    np.testing.assert_array_equal(pos,previous["xyz"])
loc = tuple(pos.T)
positive = np.ones((N,)*3,dtype=bool)
matched = positive.copy()
norms = {}
proj = {}
errors = {}
for j,model in enumerate(("l","q")):
    spec = gravity(model)
    assert len(spec)==3
    for i,r in enumerate((2,4)):
        mean, radial = aperture(spec,r)
        assert np.isfinite(mean).all() and mean.min()>0 and np.isfinite(radial).all()
        np.testing.assert_allclose(radial[loc],v[:,i,j],atol=2.e-11,rtol=1.e-10)
        errors[model+str(r)] = float(abs(radial[loc]-v[:,i,j]).max())
        if mode=="late":
            np.testing.assert_allclose(mean[loc],previous[model][:,i,2],atol=2.e-11,rtol=1.e-10)
        dx = sphere(r)
        pts = (pos[:32,None,:]+dx)%N
        check = np.column_stack([irfftn(f)[tuple(pts.transpose(2,0,1))].mean(1) for f in spec])
        np.testing.assert_allclose(mean[loc][:32],np.linalg.norm(check,axis=1),atol=2.e-11)
        norms[model,i] = mean
        proj[model,i] = radial
        positive &= radial>0
    del spec
ratios = np.empty((N,N,N,2))
for i in (0,1):
    ratios[...,i] = np.log10(norms["q",i]/norms["l",i])
    l, q = proj["l",i], proj["q",i]
    matched &= (np.maximum(l,q) <= np.minimum(l,q)*10**.03)
matched &= positive
np.testing.assert_array_equal(np.argwhere(matched),pos)
common = np.zeros_like(matched)
common[loc] = (v>0).all(axis=(1,2))
assert common.sum()==prior["all"]["all_inward"]
out = {}
for name,mask in (("box",np.ones_like(matched)),("positive",positive),("matched",matched),("common",common)):
    out[name]=report(mask)
np.savez_compressed("bulk.npz",xyz=pos,log_ratios=ratios[loc],common=common[loc])
print(json.dumps(dict(epoch=epoch,mode=mode,errors=errors,sets=out),indent=2,allow_nan=False))
