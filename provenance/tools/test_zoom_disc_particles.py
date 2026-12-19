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

    def test_dark_layers(self):
        with self.assertRaises(ValueError):
            self.measure(dark_layers=True)
        with h5py.File(self.path,"a") as f:
            f["particles/x_1"][:2] = (self.center[0]+np.array([3.,9.])/64)%1.
            f["particles/x_2"][0] = self.center[1]-.75/64
        with patch.object(halo,"CHUNK_SIZE",1):
            r = self.measure(dark_layers=True,annulus_edges_kpc=[0,1],disc_normal=[0,-2,0],
                             half_height_kpc=.1)
        a,b,c = r["dark_layers"]["shells"]
        unit = r["mass_unit_msun"]*1e-6
        self.assertAlmostEqual(a["difference_msun"]/unit,-1.)
        self.assertAlmostEqual(b["difference_msun"]/unit,8.)
        self.assertAlmostEqual(c["difference_msun"]/unit,7.)
        self.assertAlmostEqual(c["poisson_scale_msun"]/unit,np.sqrt(65.))
        self.assertEqual(c["coarser_counts"],[1,0])
        json.dumps(r,allow_nan=False)

    def test_invalid_geometry(self):
        for edges, normal in (([1,1],[1,0,0]),([1,32],[1,0,0]),([0,2],None),([0,2],[0,0,0])):
            with self.assertRaises(ValueError):
                self.measure(annulus_edges_kpc=edges,disc_normal=normal,half_height_kpc=.5)

    def test_unverified_mass_class_cannot_certify_target(self):
        with patch.object(halo, "CDM_TARGET", 1):
            result = self.measure()
        self.assertEqual(result["apertures"][0]["finest_cdm_count"], 1)
        self.assertFalse(result["finest_cdm_mass_class_checked_against_reader"])
        self.assertIsNone(result["finest_cdm_target_met_inside_r200c"])

    def test_archived_group434_classes(self):
        reader = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"
        om,levels,counts,mass = halo.initial_classes(reader)
        np.testing.assert_array_equal(levels,[8,9,10,11,12])
        self.assertEqual(counts.sum(),75559226)
        self.assertEqual(counts[-1],56748992)
        self.assertAlmostEqual(counts@mass,1-.04930169880390167/om)

    def test_calibrated_classes_distinguish_ic_level_from_amr_cap(self):
        reader = self.path.parent
        nml = ("hydro=.true.\nboxlen=1\nlevelmin=1\nlevelmax=3\n"
               "omega_m=.315\nomega_b=.063\n")
        (reader/"effective.nml").write_text(nml)
        (reader/"COMPLETE").write_text("REFERENCE_LEDGER_VERIFIED l\n")
        summary = reader/"summary.json"
        summary.write_text(json.dumps(dict(particles_by_initial_level={"1":7,"2":8},total_cdm=15)))
        om, levels, counts, masses = halo.initial_classes(reader)
        np.testing.assert_array_equal(levels, [1, 2])
        np.testing.assert_array_equal(counts, [7, 8])
        self.assertAlmostEqual(counts @ masses, 1-.063/om)
        summary.write_text(json.dumps(dict(particles_by_initial_level={"1":7,"2":8},total_cdm=16)))
        with self.assertRaisesRegex(ValueError, "total CDM"):
            halo.initial_classes(reader)
        summary.write_text(json.dumps(dict(particles_by_initial_level={"1":7,"2":8},total_cdm=15)))
        (reader/"effective.nml").write_text(nml.replace("levelmax=3", "levelmax=1"))
        with self.assertRaisesRegex(ValueError, "AMR cap"):
            halo.initial_classes(reader)
        (reader/"effective.nml").write_text(nml)
        (reader/"COMPLETE").write_text("WRONG_RUN\n")
        with self.assertRaisesRegex(ValueError, "ledger marker"):
            halo.initial_classes(reader)

    def test_conserved_classes(self):
        reader = self.path.parent
        (reader/"effective.nml").write_text(
            "hydro=.true.\nboxlen=1\nlevelmin=1\nlevelmax=2\nomega_m=.315\nomega_b=.063\n")
        record = reader/"reader_density_check.json"
        record.write_text(json.dumps(dict(levels=[dict(level=1,leaves=7),dict(level=2,leaves=8)])))
        unit = .8/64
        with h5py.File(self.path,"a") as f:
            f["header"].attrs["omega_b"] = .063
            del f["particles"]
            p = f.create_group("particles")
            p["mass"] = np.r_[np.full(7,8.),np.ones(8),.1]*unit
            p["ptypep"] = [0]*15+[1]
            for i,x in enumerate(self.center,1):
                p[f"x_{i}"] = (x+np.arange(16)/64)%1 if i==1 else np.full(16,x)
        def measure(m=unit):
            return halo.inventory(self.path,self.center,8.,1.,m,ic_reader=reader,science_radii_kpc=[2.])
        with patch.object(halo,"CHUNK_SIZE",4):
            result = measure()
        json.dumps(result,allow_nan=False)
        self.assertEqual(result["cdm_initial_classes"]["sphere_counts"],[[7,2],[7,8],[7,8],[3,0]])
        self.assertFalse(result["finest_cdm_target_met_inside_r200c"])
        self.assertTrue(result["finest_cdm_mass_class_checked_against_reader"])
        with patch.object(halo,"CDM_TARGET",1):
            self.assertTrue(measure()["finest_cdm_target_met_inside_r200c"])
        with h5py.File(self.path,"a") as f:
            f["header"].attrs["omega_b"] = .0493
        with self.assertRaisesRegex(ValueError,"baryon density"):
            measure()
        with h5py.File(self.path,"a") as f:
            f["header"].attrs["omega_b"] = .063
        with self.assertRaisesRegex(ValueError,"finest mass"):
            measure(unit/8)
        for value,reason in [(2,"spectrum"),(1,"count by IC level")]:
            with h5py.File(self.path,"a") as f:
                f["particles/mass"][0] = value*unit
            with self.assertRaisesRegex(ValueError,reason):
                measure()
        record.write_text(record.read_text().replace('"leaves": 7','"leaves": 6'))
        with self.assertRaisesRegex(ValueError,"tile"):
            measure()
