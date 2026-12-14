import unittest
import numpy as np
from analyze_qumond_spherical_reference import fourth_order_force
from ngc2403_vertical import sample
from ngc2403_vertical_grids import GRIDS, KPC_CM, rings, sensitivity


class VerticalGrids(unittest.TestCase):
    def test_sparse_against_full(self):
        for n,dx in [(12,1/24),(16,1/16)]:
            phi = np.random.default_rng(132).normal(size=(n,n,n))
            full = phi
            for axis in range(3):
                full = np.concatenate((np.flip(full,axis),full),axis=axis)
            length = 8*KPC_CM
            time = np.sqrt(length/100)
            s = np.array([1.06,2.14,3.89])
            z = [.5,1.]
            side = 2*n*dx
            meta = dict(unit_length_cm=side*length,unit_time_s=time)
            reference = sample(fourth_order_force(full,dx)/side,meta,s,z)
            for actual,expected in zip(rings(phi,s,z,length,time,dx),reference,strict=True):
                np.testing.assert_allclose(actual,expected,rtol=0,atol=2.e-12)
            with self.assertRaises(ValueError):
                rings(phi,s,[1.1],length,time,dx)

    def test_independent_extremes(self):
        data = {}
        for i,key in enumerate(GRIDS):
            # Residual constant at 1, but independent extremes permit 0.
            mid = np.array([2.+i,2.,2.])
            vertical = .5*mid+[1.,3.,-2.]
            data[key] = dict(spherical_radii_kpc=[2.,2.,2.],heights_kpc=[1.],
                             midplane_excess_m_s2=mid,vertical_excess_m_s2=[vertical],
                             vertical_residual_m_s2=[vertical-.5*mid])
        out = sensitivity(data)
        np.testing.assert_allclose(out['spherical_pair_error_floor_m_s2'],[[0.,2.,4/3]])
        data.pop(GRIDS[-1])
        with self.assertRaises(ValueError):
            sensitivity(data)

    def test_both_potentials_sampled_before_release(self):
        from ngc2403_fr02_periodic_boxes import solve_disc
        length = 64*KPC_CM
        time = 1.e16
        contract = dict(unit_length_cm=length,unit_density_g_cm3=1.e-24,
                        stellar_mass_to_light=.5,gas_taper_start_code=.3,gas_taper_end_code=.4,
                        star_exp_scaleheight_code=.02,gas_exp_scaleheight_code=.01)
        profile = np.array([[0.,1.],[.2,.1],[.3,0.]])
        s = np.array([4.,7.,12.])
        fields = []
        def capture(phi,speed):
            acc = rings(phi,s,[.5,1.],length,time,1/64)
            np.testing.assert_allclose(np.sqrt(acc[0]*s*KPC_CM/100)/1000,speed,rtol=1.e-12)
            fields.append(acc)
        solve_disc(profile,profile,contract,.5,32,s,time,1,dx=1/64,sample_field=capture)
        self.assertEqual(len(fields),2)
        self.assertTrue(np.all(fields[1][2]>fields[0][2]))
