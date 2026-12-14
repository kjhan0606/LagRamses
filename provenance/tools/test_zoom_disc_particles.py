import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

import lcdm_zoom_halo_particles as halo


class DiscParticles(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name)/"synthetic.h5"
        self.center = np.array([.984375, .5, .5])
        # 64 kpc periodic box, normal along y, one star beyond the slab.
        offsets = np.array([[1,0,0], [2,0,0], [2,0,0], [-2,0,0],
                            [2,1,0], [0,0,4], [0,0,-4], [1,0,0]])
        with h5py.File(self.path,"w") as out:
            out.create_group("header").attrs.update(aexp=1., boxlen=1., boxlen_ini=.064,
                                                     h0=100., omega_m=.315, nboundary=0)
            p = out.create_group("particles")
            p["mass"] = np.array([1,8,1,3,7,2,2,5])*1e-6
            p["ptypep"] = [0,0,1,1,1,1,1,2]
            for i, x in enumerate(((self.center+offsets/64)%1).T,1):
                p[f"x_{i}"] = x

    def measure(self, **kwargs):
        return halo.inventory(self.path,self.center,8.,1.,1e-6,**kwargs)

    def test_mass_weighted_dipole_across_chunks_and_periodic_boundary(self):
        with patch.object(halo,"CHUNK_SIZE",3):
            result = self.measure(annulus_edges_kpc=[0,2,4,6,8],disc_normal=[0,2,0],
                                  half_height_kpc=.5, science_radii_kpc=[3])
        json.dumps(result,allow_nan=False)
        a,b,c,d = result["disc_annuli"]["rings"]
        self.assertEqual(a["finest_cdm_count"],1)
        self.assertEqual(b["coarser_fraction_of_cdm_mass"],1.)
        self.assertEqual(b["stellar_particle_count"],2)
        self.assertAlmostEqual(b["stellar_effective_count"],1.6)
        self.assertAlmostEqual(b["stellar_m1_amplitude"],.5)
        self.assertAlmostEqual(b["stellar_m1_uniform_angle_rms"],1/np.sqrt(1.6))
        self.assertAlmostEqual(c["stellar_m1_amplitude"],0.)
        self.assertIsNone(d["stellar_effective_count"])
        self.assertEqual(result["science_sphere_apertures"][0]["stellar_particle_count"],3)
        self.assertEqual(self.measure()["apertures"],result["apertures"])

    def test_invalid_geometry(self):
        for edges, normal in (([1,1],[1,0,0]),([1,32],[1,0,0]),([0,2],None),([0,2],[0,0,0])):
            with self.assertRaises(ValueError):
                self.measure(annulus_edges_kpc=edges,disc_normal=normal,half_height_kpc=.5)
