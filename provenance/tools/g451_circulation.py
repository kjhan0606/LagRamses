"""Compare circulation with the first harmonic of the projected G451 gas velocity."""
import csv
import json
import re
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_gas_rotation import read_gas
from rar_zoom_ring_forces import leaf_forces, take_cells
from zoom_paired_ages import read_info
from g451_rotation_extent import interval_pairs, snapshot_rate, streaming_intervals

TAU = 2*np.pi


def arcs(centre, basis, r, level):
    """Cut the circle at every crossing of a finest-grid plane, before wrapping."""
    edges = [0., TAU]
    n = 2**level
    for c, (x, y) in zip(centre, basis[:2].T):
        amplitude = r*np.hypot(x, y)
        if amplitude == 0:
            continue
        planes = np.arange(np.ceil(n*(c-amplitude)), np.floor(n*(c+amplitude))+1)
        delta = np.arccos(np.clip((planes/n-c)/amplitude, -1., 1.))
        for sign in (-1, 1):
            edges.extend((np.arctan2(y, x)+sign*delta) % TAU)
    edges = np.unique(edges)
    width = np.diff(edges)
    mid = edges[:-1]+width/2
    keep = width > 1.e-12
    np.testing.assert_allclose(width[keep].sum(), TAU, rtol=0, atol=2.e-10)
    return mid[keep], width[keep]


def integrate(mid, width, v, rho, expansion):
    """Analytic arc averages for piecewise constant Cartesian peculiar velocity."""
    w = width/TAU
    x, y, z = v.T
    c, s = np.sinc(w)*np.array([np.cos(mid), np.sin(mid)])
    c2, s2 = np.sinc(2*w)*np.array([np.cos(2*mid), np.sin(2*mid)])
    t = y*c-x*s
    a = w@t
    b = w@(x*c+y*s)
    p, q = w@(y*c+x*s), w@(y*s-x*c)
    u, d = 2*w@(z*c), 2*w@(z*s)
    rr = .5*(x*x+y*y+(x*x-y*y)*c2)+x*y*s2
    radial2 = w@rr+2*expansion*b+expansion**2
    sigma2 = w@(x*x+y*y-rr)-a*a
    assert min(radial2, sigma2) >= -1.e-9
    for alpha in (0., .37, 1.97, 4.82):
        co, si = np.cos(alpha), np.sin(alpha)
        cot = 1/np.sqrt(3.)
        direct = 2*w@((co*y-si*x+cot*z)*(co*c+si*s))
        predicted = a+p*np.cos(2*alpha)+q*np.sin(2*alpha)+cot*(u*co+d*si)
        np.testing.assert_allclose(direct, predicted, rtol=1.e-11, atol=1.e-11)
    return dict(circulation_speed=a, density_speed=(w*rho)@t/(w@rho),
                mean_proper_radial=b+expansion, rms_proper_radial=np.sqrt(max(radial2, 0.)),
                sigma_phi=np.sqrt(max(sigma2, 0.)), planar_amplitude=np.hypot(p, q),
                p=p, q=q, u=u, d=d)


def tests():
    # A translated, rotating ring with symmetric shear and vertical motion.
    n = 128
    phi = np.arange(n)*TAU/n
    c, s = np.cos(phi), np.sin(phi)
    v = np.column_stack([10-2*s+3*s, -5+2*c+3*c, 1+4*c-7*s])
    result = integrate(phi, np.full(n, TAU/n), v, np.ones(n), 0.)
    np.testing.assert_allclose([result[k] for k in ('circulation_speed','p','q','u','d')],
                               np.sinc(1/n)*np.array([2, 3, 0, 4, -7]), atol=1.e-12)
    # A circle crossing a periodic boundary with a signed jump in v_y.
    mid, width = arcs(np.array([1., .25, .5]), np.eye(3), .12, 6)
    v = np.zeros((len(mid), 3))
    v[:, 1] = np.sign(np.cos(mid))
    result = integrate(mid, width, v, np.ones(len(mid)), 3.)
    np.testing.assert_allclose([result['circulation_speed'], result['mean_proper_radial'],
                                result['rms_proper_radial']], [2/np.pi, 3, np.sqrt(9.5)], atol=1.e-12)


def sample(handle, profiles, level, box):
    points, rings = [], []
    rays = np.arange(64)*(TAU/64)
    for name, profile in profiles['profiles'].items():
        centre = np.array(profile['xyz_box'])
        normal = np.array(profile['j_kpc_kms'])
        normal /= np.linalg.norm(normal)
        normal /= np.linalg.norm(normal)
        e1 = np.cross(np.eye(3)[np.argmin(abs(normal))], normal)
        e1 /= np.linalg.norm(e1)
        basis = np.array([e1, np.cross(normal, e1), normal])
        roles = ','.join(k for k, value in profiles['selections'].items() if value == name)
        for ring in profile['rings']:
            r = ring['r_kpc']/box
            assert 0 < r < .5
            mid, width = arcs(centre, basis, r, level)

            def position(theta):
                return centre+r*(np.outer(np.cos(theta), basis[0])+np.outer(np.sin(theta), basis[1]))

            for scale in (-.25, .25):
                np.testing.assert_array_equal(np.floor(position(mid+scale*width)*2**level),
                                              np.floor(position(mid)*2**level))
            # Include the centre in the same AMR lookup. A short arc
            # visiting the central leaf can fall between the 64 rays.
            points.append(np.vstack([position(np.r_[rays, mid]), centre]))
            rings.append((name, roles, ring, basis, profile['bulk_kms'], mid, width))
    h = handle['header'].attrs
    positions = np.minimum(np.vstack(points) % 1., np.nextafter(1., 0.))
    levels, rows, _ = leaf_forces(handle, positions, 8, h['nlevelmax'].item())
    rho, v, _, _ = read_gas(handle, levels, rows, take_cells)
    return rings, np.column_stack([levels, rows]), rho, v


def measure(path, stage, model, report, profiles):
    meta = read_info(path.with_name('info_'+path.stem[-5:]+'.txt'))
    with h5py.File(path) as handle:
        h = handle['header'].attrs
        assert h['levelmin'].item() == 8 and h['nboundary'].item() == 0 and h['boxlen'].item() == 1.
        assert h['nstep_coarse'].item() == report['step']
        # The standard build omits the MOND extension in its checkpoint header.
        assert np.asarray(h.get('qumond_force_enabled', 0)).item() == int(model == 'q')
        if model == 'q':
            assert h['qumond_source_generation'].item() == report['step']
        a, h0, om, box = [h[k].item() for k in ('aexp','h0','omega_m','boxlen_ini')]
        np.testing.assert_allclose([box, om, h['omega_b'].item()],
                                   [25., .315 if model == 'l' else .0493017, .0493017], rtol=1.e-6)
        np.testing.assert_allclose([a,h0,om], [meta['aexp'],meta['H0'],meta['omega_m']], rtol=1.e-12)
        units = physical_units(path, a, box, h0, om)
        np.testing.assert_allclose([a,units.box_kpc], [report['aexp'],report['box_kpc']], rtol=1.e-12)
        hubble = h0*np.sqrt(om/a**3+meta['omega_k']/a**2+meta['omega_l'])/1000
        finest = max(int(k.split('_')[1]) for k, group in handle['amr'].items()
                      if k.startswith('level_') and 'xg_1' in group and len(group['xg_1']))
        rings, cells, rho, v = sample(handle, profiles, finest, units.box_kpc)
    v *= units.box_kpc*M_PER_KPC/units.time_seconds/1000
    phi = np.arange(64)*(TAU/64)
    start = 0
    for name, roles, ring, basis, bulk, mid, width in rings:
        end = start+64+len(mid)
        x, y, _ = ((v[start:start+64]-bulk)@basis.T).T
        w = rho[start:start+64]
        projected = [np.average(x*c+y*s, weights=w) for c, s in
                     ((-np.sin(phi), np.cos(phi)), (np.cos(phi), np.sin(phi)))]
        np.testing.assert_allclose(projected, [ring['vphi_kms'], ring['vr_kms']], atol=2.e-10, rtol=1.e-10)
        assert len(np.unique(cells[start:start+64], axis=0)) == ring['distinct_cells']
        sl = slice(start+64, end)
        vals = integrate(mid, width, (v[sl]-bulk)@basis.T, rho[sl], hubble*ring['r_kpc'])
        yield dict(stage=stage, model=model, profile=name, roles=roles, radius_kpc=ring['r_kpc'],
                   rays64_speed=projected[0], rays64_cells=ring['distinct_cells'],
                   arc_cells=len(np.unique(cells[sl], axis=0)),
                   arc_max_cell_kpc=units.box_kpc / 2**int(cells[sl, 0].min()),
                   arc_centre_hits=int(np.all(cells[sl] == cells[end], axis=1).sum()), **vals)
        start = end+1
    assert start == len(v)


def tagged_support(profiles, data, hubble):
    """Compare exact circulation with the original density-weighted ring samples."""
    name = profiles['selections']['tag']
    native = profiles['profiles'][name]['rings']
    arcs_by_radius = [r for r in data if r['profile'] == name]
    if not native or [r['r_kpc'] for r in native] != [r['radius_kpc'] for r in arcs_by_radius]:
        raise ValueError("The circulation and density-weighted profiles must use the same radii")
    rays = streaming_intervals(native, hubble_kms_per_kpc=hubble)
    # integrate() already includes H R in the radial rms. Do not add it twice.
    full = streaming_intervals([
        dict(r_kpc=r['radius_kpc'], vphi_kms=r['circulation_speed'],
             vr_rms_kms=r['rms_proper_radial'], sigma_phi_kms=r['sigma_phi'],
             max_cell_kpc=r['arc_max_cell_kpc'], centre_hits=r['arc_centre_hits'])
        for r in arcs_by_radius])
    agreeing, stable = [], []
    for ray, arc, row in zip(rays['samples'], full['samples'], arcs_by_radius, strict=True):
        direction = ray['direction']
        agree = direction != 0 and direction == arc['direction']
        # For planar velocities at uniform azimuth the signed first cosine
        # coefficient spans A +/- hypot(p,q) as the line of nodes rotates.
        margin = abs(row['circulation_speed']) - row['planar_amplitude']
        if not np.isfinite(margin):
            raise ValueError("Invalid projected velocity")
        row['planar_sign_margin_kms'] = margin
        agreeing.append(direction if agree else 0)
        stable.append(direction if agree and margin > 0 else 0)
    radii = [r['r_kpc'] for r in native]

    def pairs(signs):
        return [[radii[i-1], radii[i]] for i in range(1, len(signs))
                if signs[i] and signs[i] == signs[i-1]]

    return dict(tagged_centre=name, hubble_kms_per_kpc=hubble,
                density_weighted=rays, circulation=full,
                same_sense_pairs_kpc=pairs(agreeing),
                planar_sign_stable_pairs_kpc=pairs(stable))


def shared_support(left, right):
    """A missing spin differs from a measured absence of supported pairs."""
    if left is None or right is None:
        return None
    if ([r['radius_proper_kpc'] for r in left['circulation']['samples']] !=
            [r['radius_proper_kpc'] for r in right['circulation']['samples']]):
        raise ValueError("The two cosmologies sampled different radii")

    def common(field):
        def pairs(model):
            if field in ('density_weighted', 'circulation'):
                return interval_pairs(model[field]['intervals'])
            return set(map(tuple, model[field]))
        return sorted(pairs(left) & pairs(right))

    return {field: common(field) for field in ('density_weighted', 'circulation',
                                              'same_sense_pairs_kpc', 'planar_sign_stable_pairs_kpc')}


def check_transport(directory):
    """Match the audited z=39 LLF continuation in both cosmologies."""
    policy = json.loads((directory/'policy.json').read_text())
    text = (directory/'effective.nml').read_text().lower()
    text = re.sub(r'!.*', '', text)
    solver = re.findall(r"""\briemann\s*=\s*['"]([^'"]+)['"]""", text)
    slope = re.findall(r"\bslope_type\s*=\s*([+-]?\d+)\b", text)
    if policy.get("hydro_transport") != "llf_sonic_minmod" or solver != ["llf"] or slope != ["9"]:
        raise ValueError("G451 z=39 circulation requires the verified LLF transport in both runs")


def input_profiles(directory, stage, left, right):
    report = json.loads((directory/'report.json').read_text())
    if report['stage'] != stage:
        raise ValueError("Unexpected G451 report stage")
    if stage == 'first':
        stats, profiles = {}, {}
        for model, path in zip(('l', 'q'), (left, right)):
            row = report['models'][model]
            stats[model] = row['region']
            if (row['checkpoint'] != path or
                    not np.isclose(stats[model]['aexp'], .011699877790578905, rtol=1e-11, atol=0)):
                raise ValueError("Unexpected first common G451 checkpoint")
            gas = row['gas_streaming']
            if gas['status'] not in ('measured', 'unresolved_spin'):
                raise ValueError("Invalid gas frame")
            profiles[model] = gas
    else:
        stats = report['models']
        profiles = json.loads((directory/'measurements.json').read_text())['centre_rings']
        if stage == 'z39':
            for model in ('l', 'q'):
                np.testing.assert_allclose(stats[model]['aexp'], 1/40, rtol=1.e-11, atol=0)
    return stats, profiles


def main():
    tests()
    rows, summary = [], {}
    for entry in Path('pairs.txt').read_text().splitlines():
        key, stage, left, right = entry.split()
        states, profiles = input_profiles(Path(key), stage, left, right)
        support = {}
        for model, path in zip(('l', 'q'), (left, right)):
            if path == 'q_only':
                continue
            stats = states[model]
            if profiles[model].get('status') == 'unresolved_spin':
                summary[stage+'_'+model] = dict(redshift=1/stats['aexp']-1, stars=stats['active_stars'],
                    rings=0, reason=profiles[model]['reason'], tagged_support=None)
                support[model] = None
                continue
            data = list(measure(Path(path), stage, model, stats, profiles[model]))
            support[model] = tagged_support(profiles[model], data, snapshot_rate(Path(path), stats))
            rows.extend(data)
            summary[stage+'_'+model] = dict(
                redshift=1/stats['aexp']-1, stars=stats['active_stars'], rings=len(data),
                tagged_support=support[model],
                below_both=sum(int(abs(r['circulation_speed']) < min(r['rms_proper_radial'], r['sigma_phi']))
                               for r in data),
                both_signs_planar=sum(int(abs(r['circulation_speed']) < r['planar_amplitude']) for r in data),
                max_abs_speed=max(abs(r['circulation_speed']) for r in data),
                max_density_speed_change=max(abs(r['density_speed']-r['rays64_speed']) for r in data))
        if set(support) == {'l', 'q'}:
            summary[stage+'_common_pairs_proper_kpc'] = shared_support(support['l'], support['q'])
    with open('rings.csv','w') as stream:
        names = list(rows[0]) if rows else ['stage', 'model', 'profile', 'radius_kpc']
        if any('planar_sign_margin_kms' in row for row in rows) and 'planar_sign_margin_kms' not in names:
            names.append('planar_sign_margin_kms')
        writer = csv.DictWriter(stream, fieldnames=names, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    Path('summary.json').write_text(json.dumps(summary, allow_nan=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
