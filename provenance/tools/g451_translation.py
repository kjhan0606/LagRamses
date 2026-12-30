"""Gas mass changes for periodic translations of the G451 parent footprint."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.fft import irfftn, rfftn

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid
from zoom_paired_ages import read_info

N = 256
SHAPE = (N,)*3
OM = dict(l=.315, q=.0493017, n=.0493017)
WIDTHS = (.01, .05, .10)
ZERO = (0, 0, 0)


def read(path):
    return json.loads(Path(path).read_text())


class Footprint:
    """Entry s of the correlation is the average over parent coordinates + s."""
    def __init__(self, cells, shape):
        assert cells.shape == (len(cells), 3) and np.all((cells >= 0) & (cells < shape))
        mask = np.zeros(shape)
        mask[tuple(cells.T)] = 1.
        assert mask.sum() == len(cells) > 0
        self.cells = cells
        self.shape = shape
        self.kernel = rfftn(mask).conj()/len(cells)

    def means(self, data):
        assert data.shape == self.shape and np.isfinite(data).all()
        out = irfftn(rfftn(data.astype(float, copy=False))*self.kernel, s=self.shape)
        for shift in (ZERO, (1, 2, 3), (61, 33, 9), (-32, -21, 78), (-1, -1, -1)):
            raw = data[tuple(((self.cells+shift) % self.shape).T)].mean(dtype=float)
            np.testing.assert_allclose(out[tuple(np.mod(shift, self.shape))], raw,
                                       rtol=2.e-12, atol=5.e-14)
        np.testing.assert_allclose(out.mean(), data.mean(dtype=float), atol=1.e-14, rtol=1.e-13)
        return out

    def outside(self, forbidden):
        touched = self.means(forbidden)*len(self.cells)
        np.testing.assert_allclose(touched, np.rint(touched), rtol=0, atol=2.e-10)
        return touched < .5


def padded_extent(seed, model):
    folder = seed/model/'ics/level_009'
    arr, start = grid(folder/'ic_refmap', 99, 9, omega_m=OM[model])
    # Require the one-cell centred-difference stencil to miss the fine ICs too.
    lo, hi = start//2-1, (start+arr.shape[::-1]+1)//2+1
    assert np.all((lo >= 0) & (lo < hi) & (hi <= N))
    return np.stack((lo, hi))


def contribution(j, axis):
    return .5*(np.roll(j, 1, axis)-np.roll(j, -1, axis))


def initial(seed, model, window, history, valid, checks):
    def base(name):
        field, start = grid(seed/model/'ics/level_008'/name, 99, 8, omega_m=OM[model])
        assert field.shape == SHAPE and not start.any() and np.isfinite(field).all()
        return field.T.astype(float)

    rho = base('ic_deltab')+1.
    assert rho.min() > .1
    mass = window.means(rho)
    flow = np.zeros_like(mass)
    for i, axis in enumerate('xyz'):
        flow += contribution(rho*base('ic_velb'+axis), i)
    a = .01
    hdx = 100.*np.sqrt(OM[model]/a**3+1.-OM[model])*a*25./N
    rate = window.means(flow)/mass/hdx
    # Use the actual level-12 mean for the target. All comparison volumes
    # start outside the level-9 IC rectangle and use the level-8 grid.
    coarse = mass[ZERO]
    fine = history[model+'_initial'].mean()
    mass[ZERO] = fine
    delta = mass-1.
    ds, rs = delta[valid].std(), rate[valid].std()
    assert ds > 0 and rs > 0
    checks[model] = dict(target_delta=fine-1., coarse_minus_fine=coarse-fine,
        largest_parent_density_difference=float(np.max(abs(
            rho[tuple(window.cells.T)]-history[model+'_initial']))),
        target_rate=rate[ZERO], delta_std=ds, rate_std=rs,
        target_delta_percentile=100.*np.mean(delta[valid] < delta[ZERO]),
        target_rate_percentile=100.*np.mean(rate[valid] < rate[ZERO]))
    return mass, delta/ds, rate/rs


def gas_grid(path, model, window, expected=None):
    state = read(path.parents[1]/'summary.json')
    assert state['model'] == ('newton_baryons' if model == 'n' else model)
    assert state['checkpoint_bytes'] == path.stat().st_size
    assert not any(state[name] for name in ('cumulative_births', 'active_stars', 'sinks'))
    assert (state['particles'] > 0) == (model == 'l')
    info = read_info(path.with_name('info_'+path.stem[-5:]+'.txt'))
    total = state['gas_mass_code' if model == 'n' else 'gas_mass_box']
    volume = np.zeros(SHAPE)
    mass = np.zeros(SHAPE)
    leaves = 0
    with h5py.File(path, 'r') as f:
        h = f['header'].attrs
        a, om, ob, h0, size = [h[k].item() for k in ('aexp','omega_m','omega_b','h0','boxlen_ini')]
        np.testing.assert_allclose([a, a, om], [state['aexp'], info['aexp'], info['omega_m']],
                                   atol=0., rtol=1.e-12)
        np.testing.assert_allclose([om, ob, h0, size], [OM[model], .0493017, 67.36, 25.], rtol=1.e-6)
        assert h['nstep_coarse'].item() == state['step'] == info['nstep_coarse']
        assert [h[k].item() for k in ('levelmin','nlevelmax','nboundary')] == [8,20,0]
        if model in ('q','n'):
            assert h['qumond_force_enabled'].item() == int(model == 'q')
            assert h['qumond_source_generation'].item() == state['step']
            assert h['qumond_source_mode'].item() == (127 if model == 'q' else 63)
        else:
            assert np.asarray(h.get('qumond_force_enabled', 0)).item() == 0
        for level in range(8,21):
            key = f'level_{level}'
            if key not in f['amr']:
                continue
            mesh, gas = f['amr'][key], f['hydro'][key]
            for start in range(0,len(mesh['xg_1']),32768):
                octs = slice(start, start+32768)
                sl = slice(8*start, 8*(start+32768))
                flags = mesh['son_flag'][sl]
                assert np.all((flags==0) | (flags==1))
                idx = np.flatnonzero(flags==0)
                if not len(idx):
                    continue
                leaves += len(idx)
                xyz = np.column_stack([mesh[f'xg_{d}'][octs] for d in (1,2,3)])
                pos = 2*grid_parent_coordinates(xyz,level)[idx//8]+CHILD_BITS[idx%8]
                ids = tuple((pos >> (level-8)).T)
                weight = 8.**(8-level)
                rho = gas['uold_1'][sl][idx]
                assert np.isfinite(rho).all() and rho.min() > 0.
                np.add.at(volume,ids,weight)
                np.add.at(mass,ids,rho*weight)
    assert leaves == state['leaves'] and (volume == 1.).all()
    np.testing.assert_allclose(mass.mean(), total, rtol=1.e-11, atol=0.)
    mass *= om/ob
    if expected is not None:
        np.testing.assert_allclose(mass[tuple(window.cells.T)],expected,rtol=1.e-11,atol=0.)
    meta = dict(a=a, z=1./a-1., step=state['step'], leaves=leaves, mean=mass.mean(),
                rms=(mass/mass.mean()).std(), snapshot=str(path))
    if model in ('q','n') and state['step']==160:
        ref = read('reference.json') if model=='q' else state
        np.testing.assert_allclose(meta['rms'],ref['base_grid_std_delta'],atol=0.,rtol=1.e-10)
    return window.means(mass), meta

def summary(change, mask):
    x = change[mask]
    if not len(x):
        return dict(count=0)
    assert np.isfinite(x).all()
    lo, mid, hi = np.quantile(x, [.1,.5,.9])
    return dict(count=len(x), q10=lo, median=mid, q90=hi, mean=x.mean(),
                gaining=int((x>0).sum()), losing=int((x<0).sum()),
                target_percentile=100.*np.mean(x<change[ZERO]))


def both(x, y, valid):
    u, v = x[valid], y[valid]
    return dict(count=len(u), first_gains_second_loses=int(((u>0)&(v<0)).sum()),
                second_gains_first_loses=int(((v>0)&(u<0)).sum()),
                both_gain=int(((u>0)&(v>0)).sum()), both_lose=int(((u<0)&(v<0)).sum()),
                first_greater=int((u>v).sum()))


def close(arr, width, sign=1):
    return abs(arr-sign*arr[ZERO]) <= width


def single(change, start, valid):
    _, density, flux = start
    result = dict(target=change[ZERO], outside=summary(change,valid))
    for w in WIDTHS:
        selected = valid & close(density,w)
        result[str(w)] = dict(density=summary(change,selected),
            density_flux=summary(change,selected & close(flux,w)),
            reflected=summary(change,valid & close(density,w,-1)))
    return result


def bins(writer, stage, model, z, density, change, valid):
    # Condition on initial density only. Include both tails in separate bins.
    index = np.searchsorted(np.arange(-15,16)/5.,density).astype('i1')
    size = 0
    for i in range(32):
        use = valid & (index==i)
        count = int(use.sum())
        if count:
            x = density[use]
            s = summary(change,use)
            writer.writerow([stage,model,z,i,count,x.min(),x.mean(),x.max(),
                             s['q10'],s['median'],s['q90'],s['gaining']])
            size += count
    assert size == valid.sum()


def analyse(stage, paths, history, start, valid, window, writer):
    changes, result = {}, dict(fields={}, measurements={})
    keys = list(paths)
    for model, path in paths.items():
        column = model+'_'+stage
        expected = history[column] if column in history.dtype.names else None
        final, meta = gas_grid(path,model,window,expected)
        result['fields'][model] = meta
        mass, density, _ = start[model]
        change = final/mass-1.
        changes[model] = change
        result['measurements'][model] = single(change,start[model],valid)
        bins(writer, stage, model, meta['z'], density, change, valid)
        print(stage,model,'target fractional change',change[ZERO],flush=True)
    a,b = keys
    x,y = changes[a],changes[b]
    np.testing.assert_allclose(result['fields'][a]['a'],result['fields'][b]['a'],rtol=1.e-11,atol=0.)
    result['first_second'] = keys
    if keys==['q','n']:
        assert start['q'] is start['n'] and stage=='epoch'
        assert all(result['fields'][m]['step']==160 for m in keys)
        diff = x-y
        result['measurements']['q_minus_n'] = single(diff,start['q'],valid)
        bins(writer, stage, 'q_minus_n', meta['z'], start['q'][1], diff, valid)
    pairs = dict(outside=both(x,y,valid))
    for w in WIDTHS:
        subset = valid & close(start[a][1],w) & close(start[b][1],w)
        pairs[str(w)] = dict(density=both(x,y,subset),
            density_flux=both(x,y,subset & close(start[a][2],w) & close(start[b][2],w)),
            reflected=both(x,y,valid & close(start[a][1],w,-1) & close(start[b][1],w,-1)))
    result['pairs'] = pairs
    return result


def main(seed, mode):
    history = np.genfromtxt('parent_cells.csv.gz', delimiter=',', names=True)
    cells = np.column_stack([history['i'+d] for d in 'xyz']).astype(int)
    assert len(cells)==2015 and np.all(np.diff(history['parent_id'])>0)
    window = Footprint(cells, SHAPE)
    extent = padded_extent(seed,'q')
    np.testing.assert_array_equal(extent,padded_extent(seed,'l'))
    forbidden = np.zeros(SHAPE,dtype=bool)
    forbidden[tuple(slice(lo,hi) for lo,hi in extent.T)] = True
    assert forbidden[tuple(cells.T)].all()
    valid = window.outside(forbidden)
    assert not valid[ZERO] and valid.any()
    result = dict(mode=mode, cells=len(cells), translations=valid.size, outside=int(valid.sum()),
                  excluded_box_half_open=extent.tolist(), primary_width_sigma=.05,
                  initial={}, comparisons={})
    start = {m:initial(seed,m,window,history,valid,result['initial'])
             for m in ('q' if mode=='control' else 'lq')}
    print('Controls', int(valid.sum()), result['initial'],flush=True)
    rows = [line.split() for line in Path('snapshots.txt').read_text().splitlines()]
    assert [s for s,l,q in rows] == (['epoch'] if mode=='control' else ['epoch','resume','extend'])
    if mode=='control':
        start['n'] = start['q']
    with open('conditional.csv','x',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['stage','model','z','bin','count','min_delta_sigma','mean_delta_sigma',
                         'max_delta_sigma','q10','median','q90','gaining'])
        for stage,left,right in rows:
            pair = dict(zip('qn' if mode=='control' else 'lq', map(Path,(left,right))))
            result['comparisons'][stage] = analyse(stage,pair,history,start,valid,window,writer)
    Path('selection.json').write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__ and sys.argv[2] in ('history','control')
    main(Path(sys.argv[1]),sys.argv[2])
