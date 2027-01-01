import json
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from g451_field_growth import checkpoint, field_pair, history, Moments


def log():
    def pub(t,n,g):
        return f'RAR_QUMOND_PUBLICATION_V1 5 {t} {n} 1 1 1e-10 2e-10 0 0 {g}'
    return '\n'.join([
        pub(10,8,2), pub(11,8,16), 'RAR_QUMOND_EVOLVE_END_V1 5 10 11 1 1',
        pub(11,15,24), 'RAR_QUMOND_MPI_REGRID_V1 5 11 8 15',
        'RAR_GLOBAL_INVENTORY_V1after_native_birth 5 0.1 19 1 '+'0 '*18+'15 '+'0 '*11, pub(11,15,12)])


def run(text):
    return history(text,5,6,dict(nstep_coarse=5,unit_l=100.,unit_t=1.,aexp=.05,time=10.))


class FieldHistory(unittest.TestCase):
    def test_expansion_regrid_and_refresh(self):
        d, rows = run(log())
        self.assertAlmostEqual(d['proper_acceleration_ratio'],.75)
        self.assertAlmostEqual(d['code_norm_ratio'],6.)
        self.assertAlmostEqual(d['initial_rms_m_s2'],2.)
        np.testing.assert_allclose(rows[0,-3:],np.log([1.,1.5,.5]),atol=1e-14,rtol=0)

    def test_clock_mesh_source_and_solver_failures(self):
        for old,new in [('1e-10','1e-3'),('11 8 15','11 7 15'),('11 15 1','12 15 1'),
                        (' 0.1 19',' 0.01 19'),(' 15 0 ',' 16 0 '),('11 1 1\n','11 1 2\n')]:
            self.assertIn(old,log())
            with self.subTest(old=old),self.assertRaises((ValueError,AssertionError)):
                run(log().replace(old,new))

    def test_partial_publication(self):
        with self.assertRaises(ValueError):
            run(log()[:-3])

    def test_common_force_and_empty_chunks(self):
        w=np.array([3.,1.,0.])
        f=np.array([[0.,0.,1.],[4.,0.,1.],[0.,0.,100.]])
        whole, parts=Moments(),Moments()
        whole.add(f,w)
        for i in range(3):
            parts.add(f[i:i+1]+1.e6,w[i:i+1])
        self.assertAlmostEqual(whole.stats(1.)['rms_about_mean_m_s2'],np.sqrt(3))
        self.assertAlmostEqual(parts.stats(2.)['rms_about_mean_m_s2'],2*np.sqrt(3))
        with self.assertRaises(ValueError):
            parts.add(f,-w)

    def test_two_levels_with_refined_parent(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/'output_00005'
            out.mkdir()
            path = out/'data_00005.h5'
            (out/'info_00005.txt').write_text('boxlen = 1\nunit_l=100\nunit_t=1\naexp=.025\nnstep_coarse=4\n')
            paths = {}
            for model in 'lq':
                s=dict(model=model,step=4,aexp=.025,leaves=15,tagged_leaves=8,tagged_mass_box=.25,
                       active_stars=0,cumulative_births=0,sinks=0)
                (out.parent/'summary.json').write_text(json.dumps(s))
                with h5py.File(path,'w') as f:
                    h=f.create_group('header').attrs
                    h.update(nstep_coarse=4,aexp=.025,qumond_source_generation=4,qumond_force_enabled=1)
                    for lev in (1,2):
                        f[f'amr/level_{lev}/son_flag']=[int(lev==1)]+[0]*7
                        f[f'hydro/level_{lev}/uold_1']=np.full(8,2.)
                        f[f'hydro/level_{lev}/uold_{18 if model=="l" else 19}']=np.full(8,2. if lev==2 else 0.)
                        for axis in (1,2,3):
                            x=np.zeros(8)
                            if axis==1:
                                x[:] = [1.,-1.]*4 if lev==2 else [100.]+[0.]*7
                            f[f'gravity/level_{lev}/f_{axis}']=x
                r=checkpoint(path,model,.025,first_level=1)
                self.assertAlmostEqual(r['volume']['rms_m_s2'],np.sqrt(1/8))
                self.assertAlmostEqual(r['tracer']['rms_about_mean_m_s2'],1.)
                copy = out.parent/model
                shutil.copytree(out,copy/out.name)
                shutil.copy(out.parent/'summary.json',copy)
                paths[model] = copy/out.name/path.name
                with h5py.File(path,'r+') as f:
                    f['amr/level_1/son_flag'][0]=0
                with self.assertRaisesRegex(ValueError,'incomplete mesh'):
                    checkpoint(path,model,.025,first_level=1)
            parallel = field_pair(paths,.025,first_level=1)
            for model in 'lq':
                self.assertEqual(parallel[model],checkpoint(paths[model],model,.025,first_level=1))


if __name__ == '__main__':
    unittest.main()
