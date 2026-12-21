"""Gas and particle sampling in the same comoving volume of two pre-galactic zooms."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from peak_density_growth import snapshot
from peak_mass_weights import weights
from peak_paired_shells import sites, target
from peak_zoom_clear_radius import mesh_distance2, run, test
from ramses_snapshot_units import physical_units

VOLUME = 1_000_000
R = np.cbrt(3*VOLUME/(4*np.pi))
R_BOX = R/2**14


def measure(site, mode, qindex=None):
    assert site in sites and mode in ('early', 'zoom')
    step, epoch, number = (8, target, 1) if mode == 'early' else (621, .02000715729523397, 4)
    if qindex is not None:
        assert (site, mode, int(qindex)) == ('q_PP', 'zoom', 7)
        number = int(qindex)
    info = json.loads(Path('target.json').read_text())
    assert info['site'] == site and info['original_xyz'] == sites[site]
    centre = ((np.array(sites[site])+info['shift_xyz'])%256)*64+32
    np.testing.assert_array_equal(centre/2**14, info['shifted_box'])
    assert json.loads(Path('first.json').read_text())['total_cdm'] == 49970817
    assert R < 64
    quadrature = [weights(R, 64, n) for n in (8, 16)]
    for w, error in quadrature:
        assert abs(error) < 1.e-4 and w.min() >= 0
        np.testing.assert_allclose(w.sum(), 1., rtol=1.e-13)
    gas = {}
    for m, folder, index in [('q', 'q', number), ('l', 'run', 1)]:
        a, delta = snapshot(m, index, step, root=folder, centre=centre)
        np.testing.assert_allclose(a, epoch, rtol=1.e-10, atol=0)
        path = Path(folder, f'output_{index:05d}', f'data_{index:05d}.h5')
        with h5py.File(path) as f:
            def attr(key):
                return f['header'].attrs[key].item()
            box, om, ob = attr('boxlen_ini'), attr('omega_m'), attr('omega_b')
            np.testing.assert_allclose([box, ob, attr('h0')], [100, .0493017, 67.36], rtol=1.e-6)
            units = physical_units(path, a, box, attr('h0'), om)
            if m == 'q':
                qmesh = mesh_distance2(f, centre/2**14)
                assert np.isfinite(qmesh).all()
        # Normalize the quadrature to the exact analytic volume.
        mean_mass = units.mass_msun*(ob/om)*VOLUME/8**14
        d8, d16 = [(delta*w).sum() for w, _ in quadrature]
        gas[m] = dict(mean_density_mass_msun=mean_mass, contrast=d16,
                      gas_msun=(1+d16)*mean_mass, quadrature_shift=d16-d8,
                      radius_proper_kpc=units.box_kpc*R_BOX)
    for key in ('mean_density_mass_msun', 'radius_proper_kpc'):
        np.testing.assert_allclose(gas['l'][key], gas['q'][key], rtol=1e-6)
    cdm = run(mode, site=site, common=(R_BOX, qmesh.min()))
    enclosed_dm = cdm['fixed_fine_count']*cdm['fine_particle_msun']
    if cdm['fixed_inside_clear']:
        gas['l']['gas_fraction'] = gas['l']['gas_msun']/(enclosed_dm + gas['l']['gas_msun'])
    for key in list(cdm):
        if key.startswith('r_'):
            cdm[key+'_ckpc_h'] = cdm.pop(key)*100000
    return dict(site=site, mode=mode, aexp=epoch, centre_l14=centre.tolist(),
                volume_l14=VOLUME, radius_ckpc_h=R_BOX*100000, gas=gas, cdm=cdm,
                q_limiting_leaf_level=int(qmesh.argmin()+8))


if __name__ == '__main__':
    assert test()['control']
    print(json.dumps(measure(*sys.argv[1:]), indent=2, allow_nan=False))
