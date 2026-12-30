"""Bound the finest CDM count for every possible R200c sphere in G451.

Also measure both baryonic distributions at the two previously selected gas
peaks. Those fixed apertures do not identify galaxies or bound mass.
"""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units

RADII = np.array([.25, .5, 1., 2., 4., 8.])  # proper kpc, as in g451_centre_rings
TARGET = 1_000_000
LBASE = 8
N = 2**LBASE
BLOCK = 2**18
# Inflate positive mass sums before excluding a radius. Even adding 10^9
# nonnegative doubles to one bin has a worst-case relative error < 1.2e-7.
MARGIN = 1.e-6


def density_factor(a, om, ol, ok):
    """200 times critical density in the mean matter units of units.f90."""
    assert 0 < a <= 1 and 0 < om <= 1 and abs(om+ol+ok-1) < 1.e-6
    return 200*(om + ok*a + ol*a**3)/om


def neighbors(grid):
    """Sum each 3x3x3 block with periodic boundaries."""
    assert grid.ndim == 3 and min(grid.shape) >= 3
    for axis in range(3):
        grid = np.roll(grid, 1, axis) + grid + np.roll(grid, -1, axis)
    return grid


def coarsen(grid):
    n = len(grid)//2
    return grid.reshape(n, 2, n, 2, n, 2).sum(axis=(1, 3, 5))


def all_centres(mass, counts, density, box_kpc):
    """Necessary conditions only. A nonempty candidate set needs a halo finder.

    At width w, a sphere with r <= w lies in the 3x3x3 block around
    the voxel that contains its centre. For r > w/2, its total mass
    must exceed (4 pi/3) density (w/2)^3. Start at zero for the finest
    grid. Sum the entire block, including all boundary material.
    """
    n = len(mass)
    assert n >= 4 and (n & (n-1)) == 0 and counts.shape == mass.shape == (n, n, n)
    assert np.isfinite(mass).all() and mass.min() >= 0 and density > 0 and box_kpc > 0
    assert counts.dtype == np.int64 and counts.min() >= 0
    total = float(mass.sum())
    coefficient = 4*np.pi/3*density
    bands, lo = [], 0.
    while len(mass) >= 4:
        width = 1./len(mass)
        threshold = coefficient * lo**3
        possible = neighbors(mass)
        peak = float(possible.max())
        cover = possible*(1+MARGIN) >= threshold
        number = int(cover.sum())
        limit = int(neighbors(counts)[cover].max()) if number else 0
        bands.append(dict(low_kpc=lo*box_kpc, high_kpc=width*box_kpc,
                          mass_needed_code=threshold, max_block_mass_code=peak,
                          blocks_not_excluded=number, max_fine_count=limit))
        lo = width
        if coefficient * lo**3 > total*(1+MARGIN):
            break
        mass, counts = coarsen(mass), coarsen(counts)
    # The mass of the whole periodic box excludes every larger sphere up to half a box.
    assert coefficient * lo**3 > total*(1+MARGIN)
    upper = max(b['max_fine_count'] for b in bands)
    return dict(target=TARGET, required_density_over_mean=density, total_mass_code=total,
                radius_limit_from_box_mass_kpc=(total*(1+MARGIN)/coefficient)**(1/3)*box_kpc,
                bands=bands, upper_bound=upper,
                status='excluded_everywhere' if upper < TARGET else 'requires_halo_measurement')


class Apertures:
    """Cumulative counts by object or cell centre, with gas boundary bounds."""

    def __init__(self, centre, box_kpc, radii=RADII):
        self.centre = np.asarray(centre, dtype=float)
        assert self.centre.shape == (3,) and np.all((self.centre >= 0) & (self.centre < 1))
        self.radii = np.asarray(radii, dtype=float)
        self.r = self.radii/box_kpc
        assert 0 < self.r[0] and self.r[-1] < .5 and np.all(np.diff(self.r) > 0)
        self.hist = {}

    def add(self, species, xyz, mass, half=0.):
        # The input arrays come from positive-mass particles or entire leaf cells.
        delta = np.abs(xyz-self.centre)
        delta = np.minimum(delta, 1.-delta)
        near = np.all(delta <= self.r[-1]+half+1.e-15, axis=1)
        delta, m = delta[near], mass[near]

        def accumulate(label, dist, weights=None):
            idx = np.searchsorted(self.r, dist, side='left')
            hist = np.bincount(idx, weights=weights, minlength=len(self.r)+1)[:-1]
            self.hist[label] = self.hist.get(label, 0) + hist

        d = np.linalg.norm(delta, axis=1)
        accumulate(species+'_count', d)
        accumulate(species+'_code', d, m)
        if species == 'gas':
            # Closest/farthest distances bound the contribution of a cut cell.
            assert half > 0
            accumulate('gas_lower_code', np.linalg.norm(delta+half, axis=1)+1.e-15, m)
            accumulate('gas_upper_code', np.linalg.norm(np.maximum(delta-half, 0), axis=1)-1.e-15, m)

    def rows(self, unit):
        values = {k: v.cumsum() for k, v in self.hist.items()}
        result = []
        for i, radius in enumerate(self.radii):
            row = dict(radius_kpc=float(radius))
            for name in ('gas', 'star', 'sink', 'fine_cdm', 'coarse_cdm'):
                row[name+'_count'] = int(values[name+'_count'][i]) if name+'_count' in values else 0
                row[name+'_msun'] = float(values[name+'_code'][i])*unit if name+'_code' in values else 0.
            for bound in ('lower', 'upper'):
                row['gas_'+bound+'_msun'] = float(values['gas_'+bound+'_code'][i])*unit
            assert row['gas_lower_msun'] <= row['gas_msun']*(1+MARGIN)
            assert row['gas_msun'] <= row['gas_upper_msun']*(1+MARGIN)
            gas = row['gas_count']
            row['mean_cell_msun'] = row['gas_msun']/gas if gas else None
            dark = row['fine_cdm_msun'] + row['coarse_cdm_msun']
            row['coarse_cdm_fraction'] = row['coarse_cdm_msun']/dark if dark else None
            result.append(row)
        return result


def gas_cells(f, apertures, total):
    leaves, volume = 0, np.zeros((N, N, N))
    for level in range(8, 21):
        name = f'level_{level}'
        if name not in f['amr']:
            continue
        mesh = f['amr'][name]
        rho = f['hydro'][name]['uold_1']
        assert rho.size == mesh['son_flag'].size == 8*mesh['xg_1'].size
        for first in range(0, rho.size, BLOCK):
            sl = slice(first, first+BLOCK)
            flags = mesh['son_flag'][sl]
            assert np.all((flags == 0) | (flags == 1))
            use = np.flatnonzero(flags == 0)
            if not len(use):
                continue
            octs = slice(first//8, (first+BLOCK)//8)
            centres = np.column_stack([mesh[f'xg_{i}'][octs] for i in (1, 2, 3)])
            parent = grid_parent_coordinates(centres, level)
            pos = 2*parent[use//8]+CHILD_BITS[use%8]
            base = tuple((pos >> (level-LBASE)).T)
            mass = rho[sl][use]*8.**(-level)
            assert np.all(np.isfinite(mass) & (mass > 0))
            np.add.at(volume, base, 8.**(LBASE-level))
            np.add.at(total, base, mass)
            xyz = (pos+.5)*2.**(-level)
            for ap in apertures.values():
                ap.add('gas', xyz, mass, 2.**(-level-1))
            leaves += len(mass)
    # Dyadic volumes are exact through level 20.
    assert np.all(volume == 1.)
    return leaves, float(total.sum())


def add_points(kind, xyz, mass, total, apertures, fine=None):
    assert np.isfinite(xyz).all() and np.all((xyz >= 0) & (xyz <= 1))
    assert np.all(np.isfinite(mass) & (mass >= 0))
    xyz = xyz % 1.
    bins = tuple((len(total)*xyz).astype(np.int64).T)
    np.add.at(total, bins, mass)
    if fine is not None:
        np.add.at(fine, bins, 1)
    for ap in apertures.values():
        ap.add(kind, xyz, mass)


def catalogue(f, apertures, total, fine, ledger):
    from g451_repack import stored_values

    p, sinks = f['particles'], f['sinks']
    n = int(p.attrs['npart_total'].item())
    nsink = int(sinks.attrs['nsink'].item())
    ncdm = ledger['count'] if fine is not None else 0
    by_id = np.zeros(ncdm, dtype='<f8')
    ids = stored_values(p['identity'])
    assert ids.shape == p['mass'].shape == p['ptypep'].shape == (n,)
    clouds = np.zeros(nsink)
    stars = dark = samples = 0
    star_mass = 0.
    for first in range(0, n, BLOCK):
        sl = slice(first, first+BLOCK)
        tag, mass, identity = p['ptypep'][sl], p['mass'][sl], ids[sl]
        xyz = np.column_stack([p[f'x_{k}'][sl] for k in (1, 2, 3)])
        assert np.isin(tag, [0, 1, 2]).all() and np.all(np.isfinite(mass) & (mass >= 0))
        star, dm, cloud = tag == 1, tag == 0, tag == 2
        if star.any():
            assert (identity[star] > 0).all()
            stars += int(star.sum())
            star_mass += float(mass[star].sum())
            add_points('star', xyz[star], mass[star], total, apertures)
        if cloud.any():
            # Cloud particles sample a single BH. Use the physical sink only once.
            assert np.all((identity[cloud] < 0) & (identity[cloud] >= -nsink))
            np.add.at(clouds, -identity[cloud]-1, mass[cloud])
            samples += int(cloud.sum())
        if dm.any():
            assert fine is not None and np.all((identity[dm] > 0) & (identity[dm] <= ncdm))
            assert np.all(mass[dm] >= ledger['lightest_mass'])
            dark += int(dm.sum())
            by_id[identity[dm]-1] = mass[dm]
            light = mass == ledger['lightest_mass']
            for name, take, grid in (('fine_cdm', dm & light, fine), ('coarse_cdm', dm & ~light, None)):
                if take.any():
                    add_points(name, xyz[take], mass[take], total, apertures, grid)
    assert n == dark + stars + samples and dark == ncdm
    result = dict(particles=n, cdm=dark, stars=stars, stellar_mass_code=star_mass,
                  sinks=nsink, sink_mass_code=0., cloud_samples=samples)
    if fine is not None:
        # Exactly ncdm positive masses and ncdm occupied IDs also rule out duplicates.
        assert (by_id > 0).all() and hashlib.sha256(by_id).hexdigest() == ledger['mass_by_id_sha256']
        assert int(fine.sum()) == ledger['position']['lightest']['count']
        result.update(fine_cdm=int(fine.sum()), dark_mass_code=float(by_id.sum()))
    if nsink:
        idx = sinks['idsink'][:]
        np.testing.assert_array_equal(idx, np.arange(1, nsink+1))
        mass = sinks['msink'][:]
        assert mass.shape == (nsink,) and mass.min() > 0
        np.testing.assert_allclose(clouds, mass, rtol=1.e-10, atol=0)
        xyz = np.column_stack([sinks[f'xsink_{k}'][:] for k in (1, 2, 3)])
        add_points('sink', xyz, mass, total, apertures)
        result['sink_mass_code'] = float(mass.sum())
    return result


def read(path):
    return json.loads(Path(path).read_text())


def measure(path, model, pair, ledger):
    s = read(path.parents[1]/'summary.json')
    ref = pair['models'][model]
    assert s['model'] == model and s['checkpoint_bytes'] == path.stat().st_size
    with h5py.File(path, 'r') as f:
        h = f['header'].attrs
        a, om, ob, ol, ok, width, h0 = [h[k].item() for k in (
            'aexp', 'omega_m', 'omega_b', 'omega_l', 'omega_k', 'boxlen_ini', 'h0')]
        assert h['nstep_coarse'].item() == s['step'] == ref['step']
        assert h['boxlen'].item() == 1 and h['nboundary'].item() == 0 and h['ndim'].item() == 3
        assert h['levelmin'].item() == LBASE and h['nlevelmax'].item() == 20
        assert np.asarray(h.get('qumond_force_enabled', 0)).item() == int(model == 'q')
        if model == 'q':
            assert h['qumond_source_generation'].item() == s['step']
        else:
            np.testing.assert_allclose(ledger['lightest_mass'], (1.-ob/om)*8**-12, rtol=1.e-6, atol=0)
        np.testing.assert_allclose([a, a], [s['aexp'], ref['aexp']], rtol=1.e-12, atol=0)
        np.testing.assert_allclose([om, ob, ol, ok, width, h0],
            [.315 if model == 'l' else .0493017, .0493017, 1.-om, 0., 25., 67.36], rtol=1.e-6, atol=2.e-8)
        units = physical_units(path, a, width, h0, om)
        np.testing.assert_allclose(units.box_kpc, ref['box_kpc'], rtol=1.e-12, atol=0)
        aps = {key: Apertures(info['peaks']['full']['xyz_box'], units.box_kpc)
               for key, info in pair['models'].items()}
        total = np.zeros((N, N, N))
        leaves, gas = gas_cells(f, aps, total)
        assert leaves == s['leaves'] and leaves + s['particles'] + s['sinks'] < 10**9
        np.testing.assert_allclose(gas, s['gas_mass_box'], rtol=1.e-11, atol=0)
        fine = np.zeros(total.shape, dtype=np.int64) if model == 'l' else None
        inventory = catalogue(f, aps, total, fine, ledger)
    assert inventory['stars'] == s['active_stars'] == ref['active_stars']
    assert inventory['sinks'] == s['sinks'] == ref['sinks'] and inventory['particles'] == s['particles']
    np.testing.assert_allclose(inventory['stellar_mass_code'], s['active_stellar_mass_code'], rtol=1.e-10, atol=0)
    expected = gas + inventory['stellar_mass_code'] + inventory['sink_mass_code'] + inventory.get('dark_mass_code', 0.)
    np.testing.assert_allclose(total.sum(), expected, rtol=1.e-10, atol=0)
    result = dict(model=model, step=s['step'], aexp=a, box_kpc=units.box_kpc, unit_msun=units.mass_msun,
                  inventory=dict(**inventory, gas_cells=leaves, gas_mass_code=gas),
                  peak_apertures={key: ap.rows(units.mass_msun) for key, ap in aps.items()})
    if fine is not None:
        result['fine_mass_msun'] = ledger['lightest_mass']*units.mass_msun
        result['r200c'] = all_centres(total, fine, density_factor(a, om, ol, ok), units.box_kpc)
    return result


def main():
    stage, lp, qp = Path('snapshots.txt').read_text().split()
    pair = read('report.json')
    ledger = read('particles.json')
    assert pair['stage'] == stage and pair['scope'] == 'pair' and set(pair['models']) == {'l', 'q'}
    measurements = {}
    for key, path in [('l', lp), ('q', qp)]:
        measurements[key] = measure(Path(path), key, pair, ledger)
        print(key, measurements[key]['inventory'], flush=True)
    a, b = [measurements[m]['aexp'] for m in ('l', 'q')]
    np.testing.assert_allclose([a, 1./b-1], [b, pair['z']], rtol=1.e-11, atol=0)
    np.testing.assert_allclose(b, {'extend': .016713407728917315, 'step621': .020007157295233967,
                                   'z39': 1./40}[stage], rtol=1.e-11, atol=0)
    peaks = {m: pair['models'][m]['peaks']['full']['xyz_box'] for m in measurements}
    output = dict(stage=stage, z=pair['z'], peak_centres_box=peaks, models=measurements,
                  apertures='Proper spheres at each gas density peak in the traced volume. No galaxy selection.',
                  bound='Conditional upper bound on finest CDM count for any 200-critical sphere. LCDM only.')
    with open('resolution.json', 'x') as fp:
        json.dump(output, fp, indent=2, allow_nan=False)
        fp.write('\n')


if __name__ == '__main__':
    assert __debug__
    main()
