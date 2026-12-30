"""Comoving gas apertures at the G451 parent centres and two fixed density peaks."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid
from ramses_snapshot_units import physical_units
from zoom_paired_ages import read_info

N = 4096
BASE = 256
SIDE = N//BASE
STAGES = ('initial', 'epoch', 'resume', 'extend', 'step621', 'z39')
OM = {'l': .315, 'q': .0493017}
PEAKS = ('l', 'q')
NAMES = ('density', 'weighted', 'rate', 'advection')
CHUNK = 32768


def read(name):
    return json.loads(Path(name).read_text())


def kernel(radius, cell_centred):
    """Positions and gradients in level-12 cell widths."""
    extent = int(np.ceil(radius))
    grid_xyz = np.mgrid[-extent:extent+1, -extent:extent+1, -extent:extent+1].reshape(3, -1).T
    relative = grid_xyz + (0. if cell_centred else .5)
    u = 1. - np.sum(relative**2, axis=1)/radius**2
    mask = u > 0
    d, u = relative[mask], u[mask]
    normal = np.sum(u**3)
    w = u**3/normal
    grad = -6.*u[:, None]**2*d/(radius**2*normal)
    np.testing.assert_allclose(grad.sum(axis=0), 0., atol=1.e-13)
    return grid_xyz[mask], w, grad


def moments(data, w, grad, hubble_cell):
    """Density and its continuity estimate per unit ln a in a fixed volume.

    data holds rho/rho_bar and (rho/rho_bar) times peculiar velocity in km/s.
    A velocity along the inward window gradient adds gas to the aperture.
    """
    density, j = data[..., 0], data[..., 1:]
    weighted = density @ w
    bulk = np.einsum('bik,i->bk', j, w)/weighted[:, None]
    rate = np.einsum('bik,ik->b', j, grad)/hubble_cell
    translation = np.sum(bulk*(density @ grad), axis=1)/hubble_cell
    return np.column_stack([density.mean(axis=1), weighted, rate, translation])


class Sites:
    def __init__(self, cells, peaks, radius):
        blocks = []
        self.groups = []
        # The trace centres are at grid vertices. Each peak is a cell centre.
        for anchors, rad, centred in ((cells*SIDE+SIDE//2, radius, False),
                                      (peaks, radius, True), (peaks, radius*2, True)):
            offsets, w, grad = kernel(rad, centred)
            extra = np.arange(-int(np.ceil(rad/SIDE)), int(np.ceil(rad/SIDE))+1)
            delta = np.stack(np.meshgrid(extra, extra, extra, indexing='ij'), axis=-1).reshape(-1, 3)
            blocks.append((anchors[:, None, :]//SIDE+delta) % BASE)
            self.groups.append((anchors, offsets, w, grad))
        self.cells = cells
        self.blocks = np.unique(np.vstack([v.reshape(-1, 3) for v in blocks]), axis=0)
        self.address = np.full((BASE,)*3, -1, dtype=np.int32)
        self.address[tuple(self.blocks.T)] = np.arange(len(self.blocks))
        self.trace = self.address[tuple(cells.T)]
        self.shape = (len(self.blocks), SIDE**3)

    def index(self, xyz):
        p = self.address[tuple((xyz//SIDE).T)]
        x, y, z = (xyz % SIDE).T
        return p, (z*SIDE+y)*SIDE+x

    def sample(self, fields, hubble_cell):
        values = []
        for anchors, offsets, w, grad in self.groups:
            rows = []
            for start in range(0, len(anchors), 16):
                points = anchors[start:start+16, None, :]+offsets
                b, c = self.index(points.reshape(-1, 3) % N)
                assert b.min() >= 0
                data = fields[b, c].reshape(-1, len(w), 4)
                ready = np.isfinite(data[..., 0]).all(axis=1)
                sample = np.full((len(data), len(NAMES)), np.nan)
                if ready.any():
                    sample[ready] = moments(data[ready], w, grad, hubble_cell)
                    assert np.isfinite(sample[ready]).all()
                rows.append(sample)
            values.append(np.vstack(rows))
        return np.vstack(values)


def initial(sites, seed, model):
    """Map GRAFIC slices in z,y,x order to the same cell keys as the AMR leaves."""
    folder = seed/model/'ics/level_012'
    mask, origin = grid(folder/'ic_refmap', 99, omega_m=OM[model])
    out = np.full((*sites.shape, 4), np.nan)
    for j, name in enumerate(('deltab', 'velbx', 'velby', 'velbz')):
        arr, start = grid(folder/('ic_'+name), 99, omega_m=OM[model])
        np.testing.assert_array_equal(start, origin)
        assert arr.shape == mask.shape
        dims = np.array(arr.shape[::-1])
        for i, low in enumerate(sites.blocks*SIDE-origin):
            left, right = np.maximum(low, 0), np.minimum(low+SIDE, dims)
            if np.any(right <= left):
                continue
            sl = tuple(slice(a, b) for a, b in zip(left[::-1], right[::-1]))
            dst = tuple(slice(a, b) for a, b in zip((left-low)[::-1], (right-low)[::-1]))
            cut = mask[sl] == 1
            raw = arr[sl][cut].astype(float)
            assert np.isfinite(raw).all()
            chunk = out[i].reshape(SIDE, SIDE, SIDE, 4)[dst]
            if j == 0:
                assert np.all(raw > -.9)
                chunk[..., 0][cut] = 1.+raw
            else:
                chunk[..., j][cut] = raw*chunk[..., 0][cut]
    return out, dict(aexp=.01, h0=67.36, om=OM[model], ol=1-OM[model], ok=0.,
                     box_mpc_h=25., source_present=False)


def evolved(sites, path, model):
    summary = read(path.parents[1]/'summary.json')
    meta = read_info(path.with_name('info_'+path.stem[-5:]+'.txt'))
    assert summary['model'] == model and path.stat().st_size == summary['checkpoint_bytes']
    out = np.zeros((*sites.shape, 4))
    volume = np.zeros(sites.shape)
    count = 0
    with h5py.File(path, 'r') as f:
        h = f['header'].attrs
        assert (h['levelmin'].item(), h['nlevelmax'].item(), h['nboundary'].item()) == (8, 20, 0)
        assert h['nstep_coarse'].item() == summary['step'] == meta['nstep_coarse']
        assert np.asarray(h.get('qumond_force_enabled', 0)).item() == int(model == 'q')
        if model == 'q':
            assert h['qumond_source_generation'].item() == summary['step']
        a, h0, om, ob, width = [h[k].item() for k in ('aexp','h0','omega_m','omega_b','boxlen_ini')]
        np.testing.assert_allclose([a, h0, om, ob, width],
            [summary['aexp'], 67.36, OM[model], .0493017, 25.], rtol=1.e-6, atol=0.)
        units = physical_units(path, a, width, h0, om)
        for level in range(12, 21):
            key = f'level_{level}'
            if key not in f['amr']:
                continue
            mesh, gas = f['amr'][key], f['hydro'][key]
            for first in range(0, len(mesh['xg_1']), CHUNK):
                octs = slice(first, first+CHUNK)
                sl = slice(8*first, 8*(first+CHUNK))
                flags = mesh['son_flag'][sl]
                assert np.isin(flags, [0, 1]).all()
                leaf = np.flatnonzero(flags == 0)
                if not len(leaf):
                    continue
                xyz = np.column_stack([mesh[f'xg_{k}'][octs] for k in (1, 2, 3)])
                pos = 2*grid_parent_coordinates(xyz, level)[leaf//8] + CHILD_BITS[leaf%8]
                b, c = sites.index(pos >> (level-12))
                use = b >= 0
                if not use.any():
                    continue
                p, cell = b[use], c[use]
                wt = 8.**(12-level)
                np.add.at(volume, (p, cell), wt)
                for k in range(4):
                    data = gas[f'uold_{k+1}'][sl][leaf[use]]
                    assert np.isfinite(data).all() and (k != 0 or data.min() > 0)
                    np.add.at(out[..., k], (p, cell), wt*data)
                count += len(p)
    assert np.all((volume == 0.) | (volume == 1.)) and count > 0
    out[volume == 0] = np.nan
    out *= om/ob
    out[..., 1:] *= 100*width/a
    return out, dict(aexp=a, h0=h0, om=om, ol=meta['omega_l'], ok=meta['omega_k'], box_mpc_h=width,
                     step=summary['step'], box_kpc=units.box_kpc, cell_mass_msun=units.mass_msun*ob/om/N**3,
                     source_present=bool(summary['cumulative_births'] or summary['sinks']))


def measure(sites, seed, path, model, stage, history, radius):
    fields, meta = initial(sites, seed, model) if path is None else evolved(sites, path, model)
    d = fields[sites.trace, :, 0]
    full = np.isfinite(d).all(axis=1)
    if stage in STAGES[:4]:
        np.testing.assert_allclose(d[full].mean(axis=1), history[model+'_'+stage][full],
                                   rtol=1.e-11, atol=0)
    if path is None:
        assert full.all()
    a = meta['aexp']
    # H times a proper cell width in km/s with the declared comoving Mpc/h.
    hubble = meta['h0']*np.sqrt(meta['om']/a**3 + meta['ok']/a**2 + meta['ol'])
    hdx = hubble*meta['box_mpc_h']*a/(meta['h0']/100)/N
    assert hdx > 0
    sample = sites.sample(fields, hdx)
    meta.update(full_parent_cells=int(full.sum()), Hdx_kms=float(hdx),
                comoving_radius_mpc_h=radius*meta['box_mpc_h']/N,
                full_apertures=int(np.isfinite(sample[:-4, 0]).sum()))
    print(stage, model, meta, flush=True)
    return sample, meta


def flow(meta, arr):
    """Check an integrated estimate using only the available endpoint velocities."""
    if any(x['source_present'] for x in meta):
        return None
    step = np.diff(np.log([x['aexp'] for x in meta]))
    assert np.all(step > 0)
    dt = step.reshape((len(step),)+(1,)*(arr.ndim-2))
    observed = arr[-1, ..., 1] - arr[0, ..., 1]
    predicted, bulk = (.5*((arr[1:, ..., k]+arr[:-1, ..., k])*dt).sum(axis=0) for k in (2, 3))
    return observed, predicted, bulk


def summarize(tables, meta, labels, ntrace):
    pair = [s for s in STAGES if s+'_l' in tables and s+'_q' in tables]
    assert pair == list(STAGES[:len(pair)])
    for s in pair:
        np.testing.assert_allclose(meta[s+'_l']['aexp'], meta[s+'_q']['aexp'], rtol=1.e-11, atol=0)
    keep = np.logical_and.reduce([np.isfinite(tables[s+'_'+m][:ntrace, 0]) for s in pair for m in PEAKS])
    assert keep.any()
    result = dict(paired_stages=pair, parent_centres=ntrace, included=int(keep.sum()),
                  excluded_parent_ids=labels[:ntrace][~keep].tolist(), density_history={},
                  growth={}, peak_history={})
    for s in pair:
        x, y = (tables[s+'_'+m][:ntrace, 0][keep] for m in PEAKS)
        l0, q0 = (tables['initial_'+m][:ntrace, 0][keep] for m in PEAKS)
        result['density_history'][s] = dict(l_mean=float(x.mean()), q_mean=float(y.mean()),
            l_gaining=int((x > l0).sum()), q_gaining=int((y > q0).sum()),
            l_gaining_q_losing=int(((x > l0) & (y < q0)).sum()),
            l_above_q=int((x > y).sum()), l_growth_above_q=int((x/l0 > y/q0).sum()))
    for m in PEAKS:
        names = [s+'_'+m for s in pair]
        arr = np.stack([tables[key][:ntrace][keep] for key in names])
        change = arr[-1, :, 0]/arr[0, :, 0]-1.
        summary = dict(fractional_change_quantiles_10_50_90=np.quantile(change,[.1,.5,.9]).tolist())
        flux = flow([meta[k] for k in names], arr)
        if flux is not None:
            delta, pred, bulk = flux
            summary.update(weighted_delta_mean=float(delta.mean()), predicted_mean=float(pred.mean()),
                           bulk_mean=float(bulk.mean()), same_sign=int((delta*pred > 0).sum()),
                           weighted_delta_rms=float(np.sqrt(np.mean(delta**2))),
                           error_rms=float(np.sqrt(np.mean((delta-pred)**2))))
        result['growth'][m] = summary
    for i, label in enumerate(labels[ntrace:], start=ntrace):
        item = {}
        for m in PEAKS:
            names = [s+'_'+m for s in STAGES if s+'_'+m in tables]
            arr = np.stack([tables[k][i] for k in names])
            rows = {}
            for key, values in zip(names, arr):
                rows[key] = dict(zip(NAMES, values.tolist())) if np.isfinite(values).all() else None
            paired = arr[:len(pair)]
            if np.isfinite(paired).all():
                growth = paired[-1, 0]/paired[0, 0] - 1.
                rows['paired_fractional_change'] = float(growth)
                if label.endswith('_2'):
                    ratio = tables[names[len(pair)-1]][:ntrace, 0][keep]/tables[names[0]][:ntrace, 0][keep]
                    rows['parents_with_smaller_growth'] = int(np.sum(ratio-1. < growth))
                transport = flow([meta[k] for k in names[:len(pair)]], paired)
                if transport is not None:
                    delta, pred, bulk = transport
                    rows['paired_weighted'] = dict(observed=float(delta), predicted=float(pred),
                                                  advection=float(bulk), residual_flow=float(pred-bulk))
            item[m] = rows
        result['peak_history'][label] = item
    return result


def run(seed, resume):
    history = np.genfromtxt('parent_cells.csv.gz', delimiter=',', names=True)
    xyz = np.column_stack([history['i'+u] for u in 'xyz']).astype(int)
    assert len(xyz) == len(np.unique(xyz, axis=0)) == 2015
    assert np.all(np.diff(history['parent_id']) > 0)
    ref = read('resolution.json')
    assert ref['stage'] == 'extend'
    peaks = np.array([ref['peak_centres_box'][p] for p in PEAKS])*N-.5
    np.testing.assert_array_equal(peaks, np.rint(peaks))
    radius = 2.*N/ref['models']['l']['box_kpc']
    labels = np.array([str(int(x)) for x in history['parent_id']] +
                      [f'{m}_peak_{r}' for r in (2, 4) for m in PEAKS])
    sites = Sites(xyz, peaks.astype(int), radius)
    print('Base cells including padding', len(sites.blocks), flush=True)
    meta, tables = {}, {}
    if resume:
        meta = read('previous.json')['metadata']
        with np.load('previous.npz', allow_pickle=False) as saved:
            np.testing.assert_array_equal(saved['labels'], labels)
            tables = {name: saved[name] for name in meta}
            assert all(arr.shape == (len(labels), len(NAMES)) for arr in tables.values())
    else:
        for m in PEAKS:
            name = 'initial_'+m
            tables[name], meta[name] = measure(sites, seed, None, m, 'initial', history, radius)
    for line in Path('snapshots.txt').read_text().splitlines():
        stage, lp, qp = line.split()
        assert stage in STAGES[1:]
        for m, text in zip(PEAKS, (lp, qp)):
            if text == 'q_only':
                assert not resume and m == 'l' and stage == 'step621'
                continue
            key = stage+'_'+m
            if key in tables:
                assert resume and key == 'step621_q' and text == meta[key]['snapshot']
                continue
            tables[key], meta[key] = measure(sites, seed, Path(text), m, stage, history, radius)
            meta[key]['snapshot'] = text
    # Reproduce the independent count and enclosed mass for complete apertures.
    for m in PEAKS:
        for i, label in enumerate(labels[-4:], start=len(labels)-4):
            which, _, rad = label.split('_')
            row, = [r for r in ref['models'][m]['peak_apertures'][which] if r['radius_kpc'] == int(rad)]
            cells = len(sites.groups[1 if rad == '2' else 2][1])
            mean = tables['extend_'+m][i, 0]
            if rad == '2':
                assert np.isfinite(mean)
            if np.isfinite(mean):
                assert cells == row['gas_count']
                mass = mean*cells*meta['extend_'+m]['cell_mass_msun']
                np.testing.assert_allclose(mass, row['gas_msun'], rtol=1.e-10, atol=0)
    result = summarize(tables, meta, labels, len(xyz))
    result.update(metadata=meta, fields=list(NAMES), peak_centres=ref['peak_centres_box'],
                  cell_counts=[len(group[1]) for group in sites.groups], reference_proper_kpc=2.,
                  support='Fixed cell centres at level 12. Missing lower-resolution volumes are never filled.')
    np.savez_compressed('series.npz', labels=labels, **tables)
    with open('history.json', 'x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    with open('centres.csv', 'x', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['name','snapshot','z', *NAMES])
        for name, data in tables.items():
            for label, row in zip(labels[-4:], data[-4:]):
                writer.writerow([label, name, 1./meta[name]['aexp']-1., *(row if np.isfinite(row).all() else ['']*4)])


if __name__ == '__main__':
    assert __debug__ and sys.argv[2] in ('early', 'step621', 'z39')
    run(Path(sys.argv[1]), sys.argv[2] != 'early')
