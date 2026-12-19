import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from peak_sequential_cell_compare import compare


def snapshot(path, mode, reverse=False, perturb=False):
    with h5py.File(path, 'w') as f:
        f.create_group('header').attrs.update(qumond_source_mode=mode, qumond_source_generation=8,
            nstep_coarse=8, qumond_birth_level=14, aexp=.02, time=-2., qumond_proper_time=1.,
            boxlen_ini=100., h0=67.36, omega_m=.0493, omega_b=.0493)
        f.create_group('particles')['mass'] = np.empty(0)
        f.create_group('sinks').attrs['nsink'] = 0
        for level in range(8, 15):
            nside=2**(level-1)
            order=np.array([1,0]) if reverse else np.array([0,1])
            a=f.require_group('amr').create_group(f'level_{level}')
            for axis in range(1,4):
                a[f'xg_{axis}'] = (np.array([0.5,1.5]) if axis==1 else np.array([.5,.5]))[order]/nside
            flags=np.zeros((2,8),dtype=np.int8); flags[0,0]=1
            a['son_flag'] = flags[order].reshape(-1)
            hydro=f.require_group('hydro').create_group(f'level_{level}')
            gravity=f.require_group('gravity').create_group(f'level_{level}')
            for i in range(1,20):
                values=np.arange(16,dtype=float).reshape(2,8)+i
                if perturb and level==14 and i==1: values[1,4]+=.25
                hydro[f'uold_{i}']=values[order].reshape(-1)
            for name in ('phi','f_1','f_2','f_3'):
                gravity[name]=(np.arange(16,dtype=float).reshape(2,8)+3)[order].reshape(-1)


class Compare(unittest.TestCase):
    def test_permuted_octets_and_actual_leaf_difference(self):
        with tempfile.TemporaryDirectory() as tmp:
            a,b=Path(tmp)/'old.h5',Path(tmp)/'new.h5'
            snapshot(a,63); snapshot(b,127,reverse=True)
            same=compare(a,b)
            self.assertEqual(same['total_leaves'],105)
            self.assertEqual(same['fields']['hydro/uold_1']['max_absolute_difference'],0.)
            snapshot(b,127,reverse=True,perturb=True)
            changed=compare(a,b)
            self.assertEqual(changed['fields']['hydro/uold_1']['max_absolute_difference'],.25)
            self.assertEqual(changed['fields']['gravity/f_1']['max_absolute_difference'],0.)
            with h5py.File(b,'a') as f: f['header'].attrs['qumond_source_mode']=63
            with self.assertRaises(AssertionError): compare(a,b)


if __name__=='__main__':
    unittest.main()
