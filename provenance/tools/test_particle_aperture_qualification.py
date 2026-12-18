"""Check that an unclassified particle count cannot certify zoom resolution."""
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

import rar_particle_aperture as aperture


def fixture(path, model, ptype, mass, positions):
    with h5py.File(path, 'w') as h:
        attrs = h.create_group('header').attrs
        attrs.update(aexp=.1, boxlen=1., boxlen_ini=25., h0=67.36,
                     omega_m=.315 if model == 'lcdm' else .0493, omega_b=.0493)
        group = h.create_group('particles')
        group['ptypep'] = np.asarray(ptype, dtype=np.int32)
        group['mass'] = np.asarray(mass, dtype=np.float64)
        for axis in range(3):
            group[f'x_{axis+1}'] = np.asarray(positions, dtype=float)[:, axis]


def main():
    aperture.PARTICLE_GOAL = 3
    with TemporaryDirectory(prefix='rar-particle-qualification-') as temporary:
        root = Path(temporary)
        center = [.5, .5, .5]
        pos = [[.5,.5,.5], [.5,.5,.5], [.5,.5,.5], [.5,.5,.5], [.9,.9,.9]]
        lcdm = root/'lcdm.h5'
        # Three unclassified CDM particles and one star lie in the aperture.
        # Their total passes the numerical threshold, but no resolution field
        # exists to prove that any CDM particle is from the finest IC level.
        fixture(lcdm, 'lcdm', [0,0,0,1,1], [1,1,1,1,1], pos)
        result = aperture.particle_inventory(lcdm, 'lcdm', center, 1.)
        assert result['physical_stars_plus_cdm_count'] == 4
        assert result['aperture_raw_count_at_least_target'] is True
        assert result['aperture_meets_particle_target'] is None
        whole = aperture.particle_inventory(lcdm, 'lcdm')
        assert whole['physical_stars_plus_cdm_count'] == 5
        assert whole['aperture_raw_count_at_least_target'] is None
        assert whole['aperture_meets_particle_target'] is None

        low = root/'low.h5'
        fixture(low, 'lcdm', [0,1,2], [1,1,1], [[.5,.5,.5]]*3)
        result = aperture.particle_inventory(low, 'lcdm', center, 1.)
        assert result['physical_stars_plus_cdm_count'] == 2
        assert result['aperture_raw_count_at_least_target'] is False
        assert result['aperture_meets_particle_target'] is False

        qumond = root/'qumond.h5'
        fixture(qumond, 'qumond', [1,1,1,0,2], [1,1,1,0,1], [[.5,.5,.5]]*5)
        result = aperture.particle_inventory(qumond, 'qumond', center, 1.)
        assert result['particle_families']['zero_mass_dm_placeholders']['count'] == 1
        assert result['particle_families']['sink_cloud_records']['count'] == 1
        assert result['physical_stars_plus_cdm_count'] == 3
        assert result['aperture_meets_particle_target'] is None
        with h5py.File(qumond, 'r+') as handle:
            handle['particles/mass'][3] = 1.
        try:
            aperture.particle_inventory(qumond, 'qumond', center, 1.)
        except ValueError as error:
            assert 'positive-mass CDM' in str(error)
        else:
            raise AssertionError('Positive-mass CDM accepted in baryon-only QUMOND')
    print('PARTICLE_RESOLUTION_QUALIFICATION_TEST_PASSED')


if __name__ == '__main__':
    main()
