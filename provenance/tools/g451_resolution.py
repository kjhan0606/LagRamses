"""Bound the finest CDM count for every possible R200c sphere in G451.

Also measure both baryonic distributions at the two previously selected gas
peaks, and bracket the outermost 200-critical sphere at each peak in LCDM.
"""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units

RADII = np.array([.25, .5, 1., 2., 4., 8.])  # proper kpc, as in g451_centre_rings
# Default when a stellar RAR report is unavailable. The six historical gas
# apertures remain a separate product for the earlier CDM comparisons.
SAMPLING_RADII = (*RADII, 12., 16., 20.87)
TARGET = 1_000_000
LBASE = 8
N = 2**LBASE
BLOCK = 2**18
PROFILE_RADII = 512
# Inflate positive mass sums before excluding a radius. Even adding 10^9
# nonnegative doubles to one bin has a worst-case relative error < 1.2e-7.
MARGIN = 1.e-6


def density_factor(a, om, ol, ok):
    """200 times critical density in the mean matter units of units.f90."""
    # Output alignment can cross the a=1 threshold by roundoff.
    assert 0 < a <= 1 + 1.e-11 and 0 < om <= 1 and abs(om+ol+ok-1) < 1.e-6
    return 200*(om + ok*a + ol*a**3)/om


def cdm_mass(omega_m, omega_b, level):
    return (1. - omega_b / omega_m) * np.exp2(-3. * level)


def initial_cdm_ledger(path, hierarchy):
    """Bind the expected initial CDM mass classes to the IDs in a native checkpoint."""
    from g451_population import identities

    levels = np.arange(hierarchy['finest'], LBASE-1, -1)
    expected = np.array([hierarchy['cdm_by_level'][str(level)] for level in levels])
    ncdm = hierarchy['cdm']
    assert expected.sum() == ncdm and expected[0] > 0 and (expected >= 0).all()
    by_id = np.zeros(ncdm, dtype='<f8')
    counts = np.zeros(len(levels), dtype=np.int64)
    with h5py.File(path, 'r') as f:
        attrs = f['header'].attrs
        masses = cdm_mass(attrs['omega_m'].item(), attrs['omega_b'].item(), levels)
        boundaries = (masses[1:] + masses[:-1]) * .5
        p = f['particles']
        n = p.attrs['npart_total'].item()
        assert p['ptypep'].shape == p['identity'].shape == p['mass'].shape == (n,)
        for start in range(0, n, BLOCK):
            length = min(BLOCK, n-start)
            sl = slice(start, start+length)
            kind = p['ptypep'][sl]
            assert np.isin(kind, (0, 1, 2)).all()
            cold = kind == 0
            mass = p['mass'][sl][cold]
            ids = identities(p['identity'], start, length)[cold]
            assert (np.isfinite(mass) & (mass > 0) & (1 <= ids) & (ids <= ncdm)).all()
            classes = np.searchsorted(boundaries, mass)
            np.testing.assert_allclose(mass, masses[classes], rtol=1.e-6, atol=0)
            counts += np.bincount(classes, minlength=len(levels))
            by_id[ids-1] = mass
    np.testing.assert_array_equal(counts, expected)
    assert (by_id > 0).all(), 'Missing or duplicate initial CDM particle ID'
    light = float(by_id.min())
    assert np.count_nonzero(by_id == light) == expected[0]
    return dict(count=int(ncdm), finest_level=int(levels[0]), lightest_mass=light,
                mass_by_id_sha256=hashlib.sha256(by_id).hexdigest(),
                cdm_by_level={str(level): int(count) for level, count in zip(levels, counts, strict=True)},
                position=dict(lightest=dict(count=int(expected[0]))))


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
        # Star records may include remnants with zero current mass.
        delta = np.abs(xyz-self.centre)
        delta = np.minimum(delta, 1.-delta)
        near = np.all(delta <= self.r[-1]+half+1.e-15, axis=1)
        delta, m = delta[near], np.asarray(mass[near], dtype=float)

        def accumulate(label, dist, weights=None):
            idx = np.searchsorted(self.r, dist, side='left')
            hist = np.bincount(idx, weights=weights, minlength=len(self.r)+1)[:-1]
            self.hist[label] = self.hist.get(label, 0) + hist

        d = np.linalg.norm(delta, axis=1)
        accumulate(species+'_count', d)
        accumulate(species+'_code', d, m)
        if species in ('gas', 'star'):
            accumulate(species+'_positive', d[m > 0])
            accumulate(species+'_second', d, m*m)
        if species == 'gas':
            # Closest/farthest distances bound the contribution of a cut cell.
            assert half > 0
            accumulate('gas_lower_code', np.linalg.norm(delta+half, axis=1)+1.e-15, m)
            accumulate('gas_upper_code', np.linalg.norm(np.maximum(delta-half, 0), axis=1)-1.e-15, m)

    def sampled_rows(self, rows, radii, unit):
        """Mass sampling in spheres and shells between consecutive requested radii.

        Assign each leaf to its centre. The effective count measures the spread
        of masses, not the number of independent velocity measurements.
        """
        indices = np.searchsorted(self.radii, radii)
        if (not len(indices) or (indices >= len(self.radii)).any()
                or not np.array_equal(self.radii[indices], radii) or (np.diff(indices) <= 0).any()):
            raise ValueError("Sampling radii must be an ordered subset of the profile")

        def moments(species, lo, stop):
            if species+'_code' not in self.hist:
                return dict(positive_count=0, mass_msun=0., effective_count=None)
            def total(suffix):
                return self.hist[species+suffix][lo:stop].sum()
            n = int(total('_positive'))
            m, m2 = float(total('_code')), float(total('_second'))
            if n:
                assert m > 0 and m2 > 0
                effective = m*m/m2
                assert 1-MARGIN <= effective <= n*(1+MARGIN)
                effective = min(float(n), max(1., effective))
            else:
                assert m == m2 == 0
                effective = None
            return dict(positive_count=n, mass_msun=m*unit, effective_count=effective)

        sampled = []
        start, inner = 0, 0.
        for i in indices:
            row = dict(rows[i], shell_inner_kpc=inner)
            assert row['radius_kpc'] == self.radii[i]
            for species in ('gas', 'star'):
                enclosed = moments(species, 0, i+1)
                # Sum bins directly so a tiny shell outside a massive centre
                # is measurable even when cumulative masses round to equality.
                shell = moments(species, start, i+1)
                assert enclosed['positive_count'] <= row[species+'_count']
                np.testing.assert_allclose(enclosed['mass_msun'], row[species+'_msun'], rtol=1.e-11, atol=0)
                row[species+'_sampling'] = dict(enclosed=enclosed, shell=shell)
            sampled.append(row)
            start, inner = i+1, row['radius_kpc']
        return sampled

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


def overdensity_bracket(apertures, rows, density, total, mass_unit):
    """Bound the outermost above-threshold sphere at a specified centre."""
    def mass(row, gas_bound):
        return row['gas_'+gas_bound+'_msun'] + sum(
            row[k+'_msun'] for k in ('fine_cdm', 'coarse_cdm', 'star', 'sink'))
    r = apertures.r
    coefficient = 4*np.pi/3*density*mass_unit
    required = coefficient*r**3
    assert len(rows) == len(r) and total*mass_unit*(1+MARGIN) < required[-1]
    lower = np.array([mass(row, 'lower') for row in rows])/(1+MARGIN)
    upper = np.array([mass(row, 'upper') for row in rows])*(1+MARGIN)
    inside = np.flatnonzero(lower >= required)
    lo = int(inside[-1]) if inside.size else None

    # For an interval r_i <= r <= r_{i+1}, use the upper mass at r_{i+1}.
    # This includes crossings between samples, even if neither sample passes.
    possible = np.minimum(r, np.cbrt(upper/coefficient))
    right = float(possible[possible >= np.r_[0., r[:-1]]].max())
    hi = int(np.searchsorted(r, right))
    assert lo is None or (lo <= hi and r[lo] <= right)
    inner, outer = (rows[lo] if lo is not None else {}), rows[hi]

    def count_bound(name):
        return [inner.get(name+'_count', 0), outer[name+'_count']]

    fine = count_bound('fine_cdm')
    coarse_low, coarse_high = inner.get('coarse_cdm_msun', 0.), outer['coarse_cdm_msun']
    fine_low, fine_high = inner.get('fine_cdm_msun', 0.), outer['fine_cdm_msun']
    contamination = [coarse_low/(coarse_low+fine_high) if coarse_low+fine_high else 0.,
                     coarse_high/(coarse_high+fine_low) if coarse_high+fine_low else 0.]
    if coarse_high + fine_high == 0:
        contamination = None
    return dict(
        centre_box=apertures.centre.tolist(),
        status='radius_bracketed' if lo is not None else 'no_confirmed_sample',
        radius_kpc_bounds=[inner.get('radius_kpc'), float(right*(apertures.radii[-1]/r[-1]))],
        upper_count_aperture_kpc=outer['radius_kpc'],
        enclosed_mass_msun_bounds=[mass(inner, 'lower') if inner else 0., mass(outer, 'upper')],
        fine_cdm_count_bounds=fine, coarse_cdm_count_bounds=count_bound('coarse_cdm'),
        coarse_cdm_mass_fraction_bounds=contamination,
        stellar_count_bounds=count_bound('star'),
        gas_mass_msun_bounds=[inner.get('gas_lower_msun', 0.), outer['gas_upper_msun']],
        finest_cdm_target=TARGET,
        finest_cdm_status=('meets_target' if fine[0] >= TARGET else
                           'below_target' if fine[1] < TARGET else 'unresolved'))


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
        assert idx.shape == (nsink,) and (idx > 0).all() and len(np.unique(idx)) == nsink
        mass = sinks['msink'][:]
        assert mass.shape == (nsink,) and mass.min() > 0
        np.testing.assert_allclose(clouds, mass, rtol=1.e-10, atol=0)
        xyz = np.column_stack([sinks[f'xsink_{k}'][:] for k in (1, 2, 3)])
        add_points('sink', xyz, mass, total, apertures)
        result['sink_mass_code'] = float(mass.sum())
    return result


def read(path):
    return json.loads(Path(path).read_text())


def stellar_associations(rar, pair):
    """Use the same centres and tagged groups as the verified RAR profiles."""
    models = rar['models']
    assert rar['stage'] == pair['stage'] and set(models) == set(pair['models']) == {'l', 'q'}
    np.testing.assert_allclose([pair['models'][m]['aexp'] for m in models],
                               rar['aexp'], rtol=1.e-11, atol=0)
    selected = {}
    for model, row in models.items():
        if 'selected' not in row:
            continue
        candidate = row['selected']
        group = row['group']
        assert candidate['first_star_id'] == group['first_star_id']
        np.testing.assert_array_equal(candidate['centre_box'], group['centre_box'])
        assert 0 < candidate['stars'] == group['stars'] <= pair['models'][model]['active_stars']
        selected[model] = candidate
    return selected


def sampling_radii(rar):
    """Check the ring grid before matching it to spherical mass measurements."""
    radii = np.asarray(rar['proper_radii_kpc'], dtype=float)
    if (radii.ndim != 1 or radii.size < 3 or not np.isfinite(radii).all()
            or radii[0] <= 0 or not np.all(np.diff(radii) > 0)):
        raise ValueError("Invalid RAR radii")
    for row in rar['models'].values():
        expected = radii.tolist() if 'selected' in row else []
        if [ring['radius_kpc'] for ring in row['rings']] != expected:
            raise ValueError("Stellar frame and RAR ring radii disagree")
    return tuple(radii)


def measure(path, model, pair, ledger, *, association=None, sample_radii=SAMPLING_RADII):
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
            initial_level = ledger.get('finest_level', 12)
            assert initial_level in (12, 13)
            np.testing.assert_allclose(ledger['lightest_mass'], cdm_mass(om, ob, initial_level),
                                       rtol=1.e-6, atol=0)
        np.testing.assert_allclose([a, a], [s['aexp'], ref['aexp']], rtol=1.e-12, atol=0)
        np.testing.assert_allclose([om, ob, ol, ok, width, h0],
            [.315 if model == 'l' else .0493017, .0493017, 1.-om, 0., 25., 67.36], rtol=1.e-6, atol=2.e-8)
        units = physical_units(path, a, width, h0, om)
        np.testing.assert_allclose(units.box_kpc, ref['box_kpc'], rtol=1.e-12, atol=0)
        radii = np.union1d(RADII, sample_radii)
        if model == 'l':
            density = density_factor(a, om, ol, ok)
            # The outer sample would need two box masses to reach 200c.
            limit = units.box_kpc*np.cbrt(2/(4*np.pi/3*density))
            finest_width = units.box_kpc/2**h['nlevelmax'].item()
            radii = np.unique(np.r_[radii, np.geomspace(finest_width/2, limit, PROFILE_RADII)])
        centres = {key: info['peaks']['full']['xyz_box'] for key, info in pair['models'].items()}
        if association is not None:
            centres['stellar'] = association['centre_box']
        aps = {key: Apertures(centre, units.box_kpc, radii) for key, centre in centres.items()}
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
    profiles = {key: ap.rows(units.mass_msun) for key, ap in aps.items()}
    sampled = {key: ap.sampled_rows(profiles[key], sample_radii, units.mass_msun)
               for key, ap in aps.items()}
    result = dict(model=model, step=s['step'], aexp=a, box_kpc=units.box_kpc, unit_msun=units.mass_msun,
                  inventory=dict(**inventory, gas_cells=leaves, gas_mass_code=gas),
                  peak_apertures={key: [row for row in profiles[key] if row['radius_kpc'] in RADII]
                                  for key in pair['models']},
                  peak_sampling={key: sampled[key] for key in pair['models']},
                  sampling_scope=('Proper spheres and successive spherical shells by cell or particle centre. '
                                  'Effective count = (sum m)^2 / sum(m^2) using current positive masses. '
                                  'This statistic measures mass sampling only.'))
    if association is not None:
        result.update(stellar_association=association, stellar_apertures=sampled['stellar'])
    if fine is not None:
        result['finest_initial_cdm_level'] = initial_level
        result['fine_mass_msun'] = ledger['lightest_mass']*units.mass_msun
        result['r200c'] = all_centres(total, fine, density, units.box_kpc)
        overdensities = {key: overdensity_bracket(ap, profiles[key], density, expected, units.mass_msun)
                         for key, ap in aps.items()}
        assert all(row['fine_cdm_count_bounds'][0] <= result['r200c']['upper_bound']
                   for row in overdensities.values())
        result['overdensity_at_gas_peaks'] = {key: overdensities[key] for key in pair['models']}
        if association is not None:
            result['overdensity_at_stellar_centre'] = overdensities['stellar']
    return result


def measure_pair(paths, pair, ledger, associations, radii, workers):
    # Each worker opens one model's HDF5 file after process creation.
    if workers == 1:
        return {key: measure(path, key, pair, ledger, association=associations.get(key),
                             sample_radii=radii) for key, path in paths.items()}
    if workers != 2 or set(paths) != {'l', 'q'}:
        raise ValueError('Expected one worker per gravity model')
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=2) as pool:
        tasks = {key: pool.submit(measure, path, key, pair, ledger,
                                  association=associations.get(key), sample_radii=radii)
                 for key, path in paths.items()}
        return {key: task.result() for key, task in tasks.items()}


def main(workers=1):
    stage, lp, qp = Path('snapshots.txt').read_text().split()
    pair = read('report.json')
    ledger = read('particles.json')
    assert pair['stage'] == stage and pair['scope'] == 'pair' and set(pair['models']) == {'l', 'q'}
    rar = Path('stellar_rar.json')
    associations, radii = {}, SAMPLING_RADII
    if rar.is_file():
        report = read(rar)
        associations = stellar_associations(report, pair)
        radii = sampling_radii(report)
    measurements = measure_pair(dict(l=Path(lp), q=Path(qp)), pair, ledger, associations,
                                radii, workers)
    for key, model in measurements.items():
        print(key, model['inventory'], flush=True)
    a, b = [measurements[m]['aexp'] for m in ('l', 'q')]
    np.testing.assert_allclose([a, 1./b-1], [b, pair['z']], rtol=1.e-11, atol=0)
    if stage.startswith('z'):
        redshift = int(stage[1:])
        assert redshift >= 0 and stage == f'z{redshift}'
        expected_a = 1./(1+redshift)
    else:
        expected_a = {'extend': .016713407728917315, 'step621': .020007157295233967}[stage]
    np.testing.assert_allclose(b, expected_a, rtol=1.e-11, atol=0)
    peaks = {m: pair['models'][m]['peaks']['full']['xyz_box'] for m in measurements}
    output = dict(stage=stage, z=pair['z'], peak_centres_box=peaks, models=measurements,
                  apertures='Proper spheres at the gas density peaks and any selected RAR stellar centre.',
                  verified_rar_report=rar.is_file(),
                  bound='Conditional upper bound on finest CDM count for any 200-critical sphere. LCDM only.')
    with open('resolution.json', 'x') as fp:
        json.dump(output, fp, indent=2, allow_nan=False)
        fp.write('\n')


if __name__ == '__main__':
    import argparse
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers', type=int, choices=(1, 2), default=1)
    main(parser.parse_args().workers)
