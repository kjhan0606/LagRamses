"""Same disc apertures for a two-level periodic mesh and two CDM mass classes."""
import json
import unittest
from unittest.mock import patch

import h5py
import numpy as np

import test_rar_zoom_source as fixture
from lcdm_zoom_halo_particles import inventory


class BirthAnnuli(unittest.TestCase):
    def setUp(self):
        fixture.ZoomSource.setUp(self)
        root = self.path.parent
        (root/"effective.nml").write_text("omega_m=.315\nomega_b=.063\nboxlen=1\nhydro=.true.\nlevelmin=1\nlevelmax=2\n")
        (root/"reader_density_check.json").write_text(json.dumps(dict(levels=[
            dict(level=1,leaves=7),dict(level=2,leaves=8)])))
        self.log = root/"run.log"
        self.log.write_text(" RAR_BIRTH_MASK slot=18 min_level= 4 cut= 5.0D-1\n")
        with h5py.File(self.path,"a") as h:
            del h["particles"]
            h["particles/ptypep"] = np.zeros(15,dtype=int)
            h["particles/mass"] = np.r_[np.full(7,.1),np.full(8,.0125)]
            h["particles/x_1"] = np.r_[np.full(7,1-.75/8),np.full(8,.125/8)]
            for d in (2,3):
                h[f"particles/x_{d}"] = np.zeros(15)
            h["hydro/level_3/uold_18"] = np.r_[np.nan,np.full(511,.75)]
            h["hydro/level_4/uold_18"] = np.array([.5,2,3,4,3.75,6,7,8])

    def read(self):
        result = inventory(self.path,[0.]*3,1.,1.,.0125,ic_reader=self.path.parent,
                           disc_normal=[0.,0.,1.],half_height_kpc=.8,
                           annulus_edges_kpc=[0.,.4,.7,.8,1.2],birth_log=self.log)
        json.dumps(result,allow_nan=False)
        return result

    def test_gas_and_cdm_are_distinct(self):
        with patch("rar_zoom_birth_annuli.CHUNK",1):
            data = self.read()
        rings = data["disc_annuli"]["rings"]
        self.assertEqual([row["coarser_cdm_count"] for row in rings],[0,0,7,0])
        inner,empty,mixed,_ = [row["gas_marker"] for row in rings]
        self.assertEqual(inner["leaf_count"],2)
        self.assertAlmostEqual(inner["gas_msun"],6./4096*data["mass_unit_msun"])
        self.assertAlmostEqual(inner["marked_fraction"],4.25/6.)
        self.assertAlmostEqual(inner["passing_both_mass_fraction"],5./6.)
        self.assertIsNone(empty["marked_fraction"])
        self.assertEqual(mixed["leaf_count"],11)
        self.assertEqual(mixed["above_cut_mass_fraction"],1.)
        self.assertAlmostEqual(mixed["passing_both_mass_fraction"],18./(7*8+18))

    def test_out_of_range_and_missing_provenance(self):
        with h5py.File(self.path,"a") as h:
            h["hydro/level_4/uold_18"][4] = 5.5
        row = self.read()["disc_annuli"]["rings"][0]["gas_marker"]
        self.assertAlmostEqual(row["out_of_range_mass_fraction"],5./6.)
        self.log.write_text(self.log.read_text()*2)
        with self.assertRaisesRegex(ValueError,"exactly one"):
            self.read()
