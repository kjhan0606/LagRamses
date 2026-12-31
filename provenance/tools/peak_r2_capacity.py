"""Estimate the minimum initial hierarchy and mass resolution for the wide run."""
from pathlib import Path
import json
import numpy as np
from lcdm_g434_trace_density import grid
from scipy.ndimage import convolve, generate_binary_structure

kernel = generate_binary_structure(3,1).astype("u1")
kernel[1,1,1] = 0


def smooth(x):
    for threshold in (1,2,2):
        x |= convolve(x,kernel,output="u1",mode="constant")>=threshold
    return x


def hierarchy(root):
    cfg = json.loads((root/"l/matched.json").read_text())
    last = cfg["finest_ic"]
    box = cfg["box_mpc_h"]
    assert (last,box) in ((11,100),(14,100),(12,25),(13,25))
    raw,actual = {8:128**3},{8:128**3}
    nested = None
    for i in range(last-1,7,-1):
        tag,off = grid(root/f"l/ic{i}/ic_pvar_00013",99,i,box_mpc_h=box)
        f = np.zeros_like(tag,dtype=bool)
        if nested is not None:
            p = (np.argwhere(nested)+prev[::-1])//2-off[::-1]
            assert (p>=0).all() and (p<np.array(f.shape)).all()
            f[tuple(p.T)] = True
        raw[i+1] = int(np.count_nonzero(tag))
        assert raw[i+1]==cfg[str(i)]["marked_cells"]
        nested = smooth(smooth(f)|(tag>.5))
        assert not any(nested.take([0,-1],axis=ax).any() for ax in range(3))
        prev = off
        actual[i+1] = int(nested.sum())
    assert cfg[str(last)]["marked_cells"]==raw[last]*8
    counts = {i:8*n-actual.get(i+1,0) for i,n in actual.items()}
    assert min(counts.values())>0 and sum(n*8**(last-i) for i,n in counts.items())==8**last
    octs = (8**8-1)//7 + sum(n for i,n in actual.items() if i>8)
    assert sum(counts.values())==1+7*octs
    return dict(finest=last,grids=actual,cdm_by_level=counts,cdm=sum(counts.values()),octs=octs,
                raw_marked=raw[last]*8)

if __name__=="__main__":
    a = hierarchy(Path("compact"))
    b = hierarchy(Path("wide"))
    prior = json.loads(Path("compact.json").read_text())
    for k,name in (("grids","initial_grids"),("cdm_by_level","particles_by_initial_level")):
        assert json.loads(json.dumps(a[k]))==prior[name]
    assert a["cdm"]==prior["total_cdm"]
    # Match the physical constants of reference_zoom_mass_resolution_2026-12-19.
    mpc = 3.0856775814913673e22
    h = .6736
    density = 3*(h*1.e5/mpc)**2/(8*np.pi*6.67430e-11)
    mass = density*(100*mpc/h)**3/1.98847e30
    levels = {}
    for i in range(11,15):
        cdm = mass*(.315-.0493017)/8**i
        gas = mass*.0493017/8**i
        levels[i] = dict(mass_per_particle=cdm,mean_gas_cell=gas,
                         one_million_cdm_mass=cdm*1e6,comoving_dx_kpc=100e3/h/2**i,
                         counts_for_cdm_masses=[int(m/cdm) for m in (1e10,1e11,1e12)],
                         origin_cells=7153*8**(i-8))
    np.testing.assert_allclose([levels[14]["mass_per_particle"],levels[14]["mean_gas_cell"]],
                               [24890.5,4618.57],rtol=5e-6)
    print(json.dumps(dict(compact=a,wide=b,levels=levels,cdm_msun=[1e10,1e11,1e12]),indent=2))
