import json
import unittest
import numpy as np

from ngc2403_vertical import CM_PER_KPC, sample, compare


class Vertical(unittest.TestCase):
    def test_same_sphere(self):
        n = 32
        xyz = (np.indices((3*[n]))+.5)*8/n-4
        meta = dict(unit_length_cm=8*CM_PER_KPC,unit_time_s=np.sqrt(8*CM_PER_KPC/100))
        s = np.array([1.06,1.47,2.37])
        heights = [.5,1.]
        def result(extra):
            b = -.3*xyz
            q = b-xyz
            q[2] += 3-extra*xyz[2]
            return compare(s,heights,sample(b,meta,s,heights),sample(q,meta,s,heights))
        spherical = result(0)
        json.dumps(spherical,allow_nan=False)
        np.testing.assert_allclose(spherical["midplane_excess_m_s2"],s)
        np.testing.assert_allclose(spherical["vertical_residual_m_s2"],0.,atol=1.e-14)
        self.assertLess(spherical["fits"]["full"]["min_component_error_m_s2"],1.e-14)
        flat = result(.5)
        np.testing.assert_allclose(flat["vertical_residual_m_s2"],[[.25]*3,[.5]*3])
        self.assertAlmostEqual(flat["fits"]["with_vertical"]["min_component_error_m_s2"],.5/(1+1/s[-1]))
        with self.assertRaises(ValueError):
            sample(xyz,meta,s,[1.2])


class StreamedField(unittest.TestCase):
    def test_native_oct_order(self):
        import tempfile
        from pathlib import Path
        import h5py
        from ngc2403_lagr_rar import read_uniform
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root/"output_00001"
            out.mkdir()
            (out/"info_00001.txt").write_text("unit_l = 1e22\nunit_t = 1e15\n")
            hdf = out/"data_00001.h5"
            rng = np.random.default_rng(2403)
            coords = rng.permutation(np.indices((4,)*3).reshape(3,-1).T)
            with h5py.File(hdf,"w") as h:
                h.create_group("header").attrs.update(levelmin=3,nlevelmax=3,boxlen=1.)
                for i in range(3):
                    h[f"amr/level_3/xg_{i+1}"] = (coords[:,i]+.5)/4
                    h[f"gravity/level_3/f_{i+1}"] = rng.normal(size=512)
                h["amr/level_3/son_flag"] = np.zeros(512,int)
            expected,meta = read_uniform(root)
            for size in (1,7,64,65536):
                actual,info = read_uniform(root,oct_block=size)
                np.testing.assert_array_equal(actual,expected)
                self.assertEqual(info,meta)
            with h5py.File(hdf,"r+") as h:
                h["amr/level_3/son_flag"][-1] = 1
            with self.assertRaisesRegex(ValueError,"refined"):
                read_uniform(root,oct_block=7)
            with h5py.File(hdf,"r+") as h:
                h["amr/level_3/son_flag"][-1] = 0
                for i in range(3):
                    d = h[f"amr/level_3/xg_{i+1}"]
                    d[-1] = d[0]
            with self.assertRaisesRegex(ValueError,"duplicated"):
                read_uniform(root,oct_block=7)
