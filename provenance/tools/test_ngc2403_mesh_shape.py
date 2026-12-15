from unittest import TestCase
import numpy as np
from ngc2403_mesh_shape import M_PER_KPC, replace_fields


class MeshShape(TestCase):
    def test_velocity_conversion_and_selection(self):
        r = np.arange(1.,65.)
        tab = np.zeros(65,dtype=[(k,float) for k in ("radius_kpc","stellar_ml","vbar","vqumond","vnfw")])
        tab["stellar_ml"][:64] = .7
        tab["radius_kpc"][:64] = r
        g = dict(mesh=4096,cell_kpc=.0625,spherical_radii_kpc=r,
                 newtonian_midplane_m_s2=1000**2/(M_PER_KPC*r),
                 qumond_midplane_m_s2=3000**2/(M_PER_KPC*r),nominal_nfw_kms=np.full(64,4.))
        data = dict(grids=[g],box_kpc=256,ml=.7)
        replace_fields(tab,data,.7,4096)
        for key,v in (("vbar",1.),("vqumond",3.),("vnfw",4.)):
            np.testing.assert_allclose(tab[key][:64],v)
            self.assertEqual(tab[key][-1],0.)
        g["cell_kpc"] = .125
        with self.assertRaises(ValueError):
            replace_fields(tab,data,.7,4096)
