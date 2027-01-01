"""Compare many regular lagCAMB modes with the full native periodic grid."""
import json
from pathlib import Path
import sys
import time

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bimond_shared_dust import SharedDust
from bimond_dust_growth import RegularMatterMode
from test_chart_fft import bind


def regular_basis(k2, a0, a1):
    # Matter only, c=1, box=2 pi and rho a^3=3 in each sector.
    model = SharedDust(3, 0, mp.sqrt(int(k2)))
    first = RegularMatterMode.at(model, a0)
    def state(a, psi, delta):
        wave = RegularMatterMode.at(model, a)
        return wave.state(psi, delta * mp.exp(wave.log_gain_from(first)))

    early, late, outputs = [], [], []
    for psi, delta in ((1,0),(0,1)):
        early.append(first.state(psi, delta))
        late.append(state(a1, psi, delta))
        fields = []
        for sector in ("ordinary", "twin"):
            def drift(a):
                chart = model.ordinary_volume_chart(a, [state(a, psi, delta)])
                return a**2 * chart[sector+"_dz_dtau"][0] / (2*mp.pi)
            end = model.ordinary_volume_chart(a1, [late[-1]])
            count = end[sector+"_count"][0]
            acceleration = a1**3*model.background(a1)[1]*mp.diff(drift, a1)
            fields.append([-count/(2*mp.pi*model.k), drift(a1), acceleration])
        outputs.append(fields)
    return tuple(np.asarray(x, dtype=float) for x in (early, late, outputs))


def data(n, a0, a1, rng):
    # Use one representative of each conjugate pair and both phase quadratures.
    u = np.arange(1-n//2, n//2, dtype=np.int32)
    v = np.stack(np.meshgrid(u,u,u,indexing="ij"), axis=-1).reshape(-1,3)
    first = v[np.arange(len(v)), np.argmax(v!=0,axis=1)]
    modes = np.repeat(v[first>0],2,axis=0)
    phase = np.tile([0., np.pi/2], len(modes)//2)
    assert len(modes) == (n-1)**3-1
    coeff = rng.normal(size=(len(modes),2))*1.e-11
    early = np.empty((len(modes),4))
    late = np.empty_like(early)
    amp = np.empty((len(modes),2,3))
    lengths = np.sum(modes**2,axis=1)
    for k2 in np.unique(lengths):
        take = lengths==k2
        for dest, basis in zip((early,late,amp),regular_basis(k2,a0,a1),strict=True):
            dest[take] = np.tensordot(coeff[take],basis,axes=1)
    return modes, phase, early, late, amp


def discrepancy(actual, reference):
    axes = tuple(range(reference.ndim-1))
    scales = np.max(abs(reference),axis=axes)
    assert np.all(scales>0)
    return (np.max(abs(actual-reference),axis=axes)/scales).tolist()


def verify(n):
    _, advance, _, direct = bind()
    rng = np.random.default_rng(451)
    a0, a1 = mp.mpf(".25"), mp.mpf(".265")
    wave, phase, initial, final, amp = data(n,a0,a1,rng)
    indices = rng.integers(0,n,size=(23,3),dtype=np.int32)
    ref = np.empty((len(indices),2,10))
    assert direct(n,len(indices),len(wave),indices,wave,phase,amp,ref) == 0
    steps = 64
    grid = np.empty((n,n,n,2,10))
    state = initial.copy()
    t0 = time.perf_counter()
    status = advance(float(a0),float(a1),3.,0.,2*np.pi,n,len(wave),wave,phase,steps,state,grid)
    elapsed = time.perf_counter()-t0
    assert status == 0
    compare = grid[tuple(indices[:,::-1].T)]
    state_errors = discrepancy(state,final)
    sample_errors = [discrepancy(compare[:,i],ref[:,i]) for i in range(2)]
    divergence = sum(n*(grid[...,j+1]-np.roll(grid[...,j+1],1,axis=2-j)) for j in range(3))
    continuity = discrepancy(-divergence,grid[...,0])
    zero = np.max(abs(grid.mean(axis=(0,1,2)))/np.max(abs(grid),axis=(0,1,2)))
    assert max(state_errors)<1.e-8 and max(map(max,sample_errors))<1.e-8
    assert max(continuity)<1.e-11 and zero<1.e-11
    return dict(mesh=n, real_modes=len(wave), steps=steps, native_seconds=elapsed,
                state_relative_errors=state_errors, sampled_cells=len(indices),
                sector_component_relative_errors=sample_errors,
                divergence_relative_errors=continuity, max_relative_mean=float(zero))


if __name__=="__main__":
    mp.mp.dps=40
    print(json.dumps(dict(regular_matter_only=True, cosmological_power=False,
                          results=[verify(n) for n in (16,32)]), indent=2, allow_nan=False))
