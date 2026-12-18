"""Measure CDM mass resolution in Eulerian L8 apertures and on their CIC mesh."""
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import read_grid_keys, spatial_levels, verify_nested_mesh

mode = sys.argv[1]
if mode == "zoom":
    last = 14
    target = json.loads(Path("target.json").read_text())
    centre = (np.array(target["original_xyz"])+target["shift_xyz"]) % 256
    np.testing.assert_array_equal((centre+.5)/256, target["shifted_box"])
    expected_a = .02000715729523397
elif mode == "control":
    last = 12
    # A fixed test location only. Group 434 has a different region and box size.
    centre = np.array([128]*3)
    expected_a = .011511148041795021
else:
    raise ValueError(mode)

mesh = Path("initial.txt").read_text()
grids = {int(l):int(n) for l,n in re.findall(r"Level\s+(\d+) has\s+(\d+) grids",mesh) if int(l)>=8 and int(n)}
assert sorted(grids) == list(range(8,last+1))
expected = np.array([8*grids[l]-grids.get(l+1,0) for l in grids])
levels = np.arange(8,last+1)
assert expected @ (8**(last-levels)) == 8**last
if mode == "zoom":
    first = json.loads(Path("first.json").read_text())
    np.testing.assert_array_equal(expected,[first["particles_by_initial_level"][str(l)] for l in levels])

def distance2(cell):
    return (((cell-centre+128)%256-128)**2).sum(1)

def cic_weights(x):
    base = np.floor(x-.5).astype(int)
    frac = x-.5-base
    for corner in np.ndindex(2,2,2):
        yield distance2(base+corner), np.prod(np.where(corner,frac,1-frac),axis=1)

# Put one test mass on the last included centre and one halfway to the next cell.
test = centre + .5 + np.array([[2.,0,0],[2.5,0,0],[258.5,0,0]])
np.testing.assert_allclose(sum(w*(d<=4) for d,w in cic_weights(test)),[1,.5,.5])

with h5py.File("data.h5") as h:
    def attr(key):
        return np.asarray(h["header"].attrs[key]).item()
    np.testing.assert_allclose(attr("aexp"),expected_a,rtol=1e-10)
    assert attr("levelmin")==8 and attr("nboundary")==0 and attr("boxlen")==1
    dm = 1-attr("omega_b")/attr("omega_m")
    keys = {}
    for l in range(8,attr("nlevelmax")+1):
        if f"amr/level_{l}" not in h or not len(h[f"amr/level_{l}/xg_1"]):
            continue
        keys[l] = read_grid_keys(h,l)[0]
        if l>8:
            verify_nested_mesh(h,l,keys[l])
    assert len(keys[8])==128**3 and max(keys)<=last+1
    assert not np.any(h[f"amr/level_{max(keys)}/son_flag"][:])
    p = h["particles"]
    count = len(p["mass"])
    assert count==expected.sum()
    counts = np.zeros_like(expected)
    hist = {r:np.zeros((len(levels),len(keys)),dtype=np.int64) for r in (2,4)}
    deposit = {r:np.zeros(len(levels)) for r in hist}
    # Squared lattice radii 0..16 plus one overflow bin.
    shells = np.zeros((18,len(levels)))
    centres = np.zeros((18,len(levels)),dtype=np.int64)
    for i in range(0,count,250000):
        sl = slice(i,i+250000)
        mass = p["mass"][sl].astype(float)
        assert np.all(p["ptypep"][sl]==0) and np.isfinite(mass).all() and mass.min()>0
        birth = np.rint(np.log2(dm/mass)/3).astype(int)
        assert birth.min()>=8 and birth.max()<=last
        np.testing.assert_allclose(mass,dm*2.**(-3*birth),rtol=1e-6,atol=0)
        counts += np.bincount(birth-8,minlength=len(levels))
        x = np.column_stack([p[f"x_{a}"][sl] for a in (1,2,3)])
        assert x.min()>=0 and x.max()<1
        cell = np.floor(x*256).astype(int)
        near = (np.abs((cell-centre+128)%256-128)<=5).all(1)
        if not near.any():
            continue
        b,xyz,m = birth[near]-8,x[near],mass[near]
        d2 = distance2(cell[near])
        np.add.at(centres,(np.minimum(d2,17),b),1)
        spatial = spatial_levels(xyz,keys)
        assert spatial.min()>=8
        for r in hist:
            use = d2<=r*r
            np.add.at(hist[r],(b[use],spatial[use]-8),1)
        for d,w in cic_weights(xyz*256):
            shells += np.bincount(np.minimum(d,17)*len(levels)+b,weights=w*m,
                                  minlength=shells.size).reshape(shells.shape)
            for r in hist:
                deposit[r] += np.bincount(b,weights=w*m*(d<=r*r),minlength=len(levels))
    np.testing.assert_array_equal(counts,expected)
    population = np.bincount(((np.indices((9,9,9))-4)**2).sum(axis=0).ravel())
    radial = {}
    for k in np.flatnonzero(population[:17]):
        cumulative = shells[:k+1].sum(0)
        radial[int(k)] = dict(cells=int(population[:k+1].sum()),
                              fine_count=int(centres[:k+1,-1].sum()),
                              coarse_count=int(centres[:k+1,:-1].sum()),
                              shell_cic_mass=shells[k].tolist(),
                              cumulative_coarse_cic_fraction=float(cumulative[:-1].sum()/cumulative.sum()))
    rows = {}
    for r,table in hist.items():
        n = table.sum(1)
        mass = n*dm*2.**(-3*levels)
        assert mass.sum()>0 and deposit[r].sum()>0
        np.testing.assert_array_equal(centres[:r*r+1].sum(0),n)
        np.testing.assert_allclose(shells[:r*r+1].sum(0),deposit[r],rtol=1e-8,atol=0)
        rows[r] = dict(centres_by_birth_and_spatial_level=table.tolist(),
                       fine_centres=int(n[-1]),coarse_centres=int(n[:-1].sum()),
                       coarse_mass_fraction=mass[:-1].sum()/mass.sum(),
                       cic_mass_by_birth=deposit[r].tolist(),
                       coarse_cic_fraction=deposit[r][:-1].sum()/deposit[r].sum(),
                       fine_on_coarser_mesh=int(table[-1,:last-8].sum()))
    print(json.dumps(dict(mode=mode,centre=centre.tolist(),aexp=attr("aexp"),
                          birth_levels=levels.tolist(),spatial_levels=list(keys),
                          counts=counts.tolist(),apertures=rows,squared_radius=radial),indent=2,allow_nan=False))
