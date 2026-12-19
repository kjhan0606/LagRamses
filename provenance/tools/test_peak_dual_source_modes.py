"""Exercise the QUMOND checkpoint source-mode guard on minimal HDF5 data."""
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from peak_dual_series import check_dump


class SourceModes(unittest.TestCase):
    def test_mode_must_match_checkpoint(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'checkpoint.h5'
            volumes = np.array([8.**(-level) for level in range(8, 15)])
            expected = [sum(volumes), sum(volumes),
                        sum(v * level / 128 for v, level in zip(volumes, range(8, 15))),
                        sum(volumes)]
            with h5py.File(path, 'w') as f:
                f.create_group('header').attrs.update(qumond_source_mode=127, qumond_birth_level=14,
                    qumond_source_generation=8, nstep_coarse=8, aexp=.02)
                for level in range(8, 15):
                    name=f'level_{level}'
                    f.require_group('amr').create_group(name)['son_flag'] = [0]
                    gas=f.require_group('hydro').create_group(name)
                    for index, value in ((1,1.),(2,0.),(3,0.),(4,0.),(5,1.),(18,level/128),(19,1.)):
                        gas[f'uold_{index}'] = [value]
                    gravity=f.require_group('gravity').create_group(name)
                    for index, value in ((1,1.),(2,0.),(3,0.)):
                        gravity[f'f_{index}'] = [value]
            result=check_dump(path,expected,.02,7,source_mode=127)
            self.assertEqual(result['leaves'],7)
            with self.assertRaises(AssertionError):
                check_dump(path,expected,.02,7)
            with self.assertRaises(AssertionError):
                check_dump(path,expected,.02,7,source_mode=999)
            with h5py.File(path, 'a') as f:
                f['header'].attrs['qumond_source_mode'] = 63
            self.assertEqual(check_dump(path,expected,.02,7)['leaves'],7)
            with self.assertRaises(AssertionError):
                check_dump(path,expected,.02,7,source_mode=127)


if __name__ == '__main__':
    unittest.main()
