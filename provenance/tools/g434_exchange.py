"""Offline conservative face exchange test on complete level-12 stencils only."""
import csv
from pathlib import Path
import runpy

import numpy as np

adv = runpy.run_path("g434_advect.py")
assert Path("transport.csv").read_bytes() == Path("expected.csv").read_bytes()
ctx = adv["ctx"]
xyz = ctx["xyz"].reshape(-1,3)
cube = ctx["cube"]
old = cube[tuple(xyz.T)][:,:18]
target = 8*ctx["pick"]
assert np.all(xyz[target] == 18)
energy = ctx["energy"]
N = len(xyz)
assert N == 17664
# Fortran axes: component, side, direction, child x/y/z, method, dt, oct.
flux = np.fromfile("exchanges.bin").reshape(-1,2,2,8,6,18)
flux = flux.transpose(1,2,0,3,4,5).reshape(2,2,N,6,18)
assert np.isfinite(flux).all()
lookup = np.full(cube.shape[:3],-1,int)
lookup[tuple(xyz.T)] = np.arange(N)
offsets = np.repeat(np.eye(3,dtype=int),2,axis=0)*np.tile([-1,1],3)[:,None]
near = xyz[:,None]+offsets[None]
neighbors = lookup[tuple(near.transpose(2,0,1))]
cells, sides = np.nonzero(neighbors>=0)
others = neighbors[cells,sides]
assert np.all(neighbors[others, sides^1] == cells)
assert (neighbors[target]>=0).all()
edge = (neighbors<0).any(axis=1)
gamma = 5/3


def K(u):
    return energy(u) / u[...,0]**gamma


k0 = K(old)
kmin = np.minimum(k0, K(cube[tuple(near.transpose(2,0,1))]).min(axis=1))
assert np.all(kmin>0)
rows = []
for t,dt in enumerate((.085,.0425)):
    high, low = flux[t]
    for j, face in ((0,high),(3,low)):
        np.testing.assert_array_equal(face[cells,sides], -face[others,sides^1])
        delta = ctx["du"][:,t,j].reshape(N,5)
        scale = abs(face[:,:,:5]).sum(axis=1)
        assert np.all(abs(face[:,:,:5].sum(axis=1)-delta)<=2.e-13*np.maximum(scale,1.e-40))
    for label, fraction in (("HLLC2",None),("LLF9",None),("positive",0.),("90pct",.90),
                            ("95pct",.95),("99pct",.99),("minimum",1.)):
        # All tests except pure LLF9 leave outer fluxes unchanged. Mark both
        # copies of a shared face. No flux outside this complete set is modified.
        chosen = np.full((N,6),label=="LLF9",bool)
        initial_bad = 0
        for sweep in range(N+1):
            applied = np.where(chosen[:,:,None], low, high)
            new = old+applied.sum(axis=1)
            kn = K(new)
            if fraction is None:
                break
            bad = (kn<=0) | (kn < fraction*kmin)
            if not sweep:
                initial_bad = int(bad.sum())
            mark = bad[cells] | bad[others]
            if np.all(chosen[cells[mark],sides[mark]]):
                break
            chosen[cells[mark],sides[mark]] = True
        else:
            raise RuntimeError("Face set did not stabilize")
        np.testing.assert_array_equal(applied[cells,sides], -applied[others,sides^1])
        boundary = applied[neighbors<0]
        if fraction is not None:
            np.testing.assert_array_equal(boundary, high[neighbors<0])
        # Accumulate in extended precision and account for rounding of each final state.
        net = np.sum(new.astype(np.longdouble)-old,axis=0)
        exact = boundary.sum(axis=0,dtype=np.longdouble)
        norm = np.sum(abs(old)+abs(new)+abs(applied).sum(axis=1),axis=0,dtype=np.longdouble)
        rel = np.abs(net-exact)/np.maximum(norm,1.e-100)
        assert np.max(rel)<1.e-14
        deficit = kn < kmin
        failed = (kn<=0) if fraction is None else (kn<=0)|(kn<fraction*kmin)
        changed = chosen.any(axis=1)
        rows.append(dict(dt=dt,rule=label,steps=sweep,shared_faces=len(cells)//2,
            replaced=int(chosen[cells,sides].sum()//2),changed_cells=int(changed.sum()),
            initial_violations=initial_bad,remaining=int(failed.sum()),interior_remaining=int((failed & ~edge).sum()),
            below_local_minimum=int(deficit.sum()),nonpositive=int((kn<=0).sum()),
            target_K_over_min_before=k0[target]/kmin[target],target_K_ratio=kn[target]/k0[target],
            target_heat_ratio=energy(new)[target]/energy(old)[target],target_faces=int(chosen[target].sum()),
            worst_K_over_min=float(np.min(kn/kmin)),regional_heat_ratio=energy(new).sum()/energy(old).sum(),
            max_balance_residual=float(rel.max())))
with open("exchange.csv","x") as f:
    stream=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
    stream.writeheader()
    for r in rows:
        assert all(np.isfinite(x) for x in r.values() if not isinstance(x,str))
        stream.writerow(r)
