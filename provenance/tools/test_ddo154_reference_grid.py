import contextlib
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import ddo154_reference_grid as grid
import ddo154_radius_pair as paired
from ddo154_fixed_field import density_reference,disc_plane_force_components
from analyze_qumond_spherical_reference import discrete_reference


class ReferenceGrid(unittest.TestCase):
    def test_octant_matches_full_periodic_disc(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            table = np.array([[0.,.1],[.04,.08],[.12,.005],[.14,0.]])
            for name in ("star_profile_code.dat","hi_profile_code.dat"):
                np.savetxt(folder/name,table,header="4",comments="")
            length = 64*grid.KPC_CM
            source = dict(unit_length_cm=length,unit_density_g_cm3=1.e-24,stellar_mass_to_light=.5,
                          star_exp_scaleheight_code=.003,gas_exp_scaleheight_code=.01,
                          gas_taper_start_code=.12,gas_taper_end_code=.14)
            r = np.concatenate(list(grid.TRIPLETS.values()))
            for side in (1,2):
                dx = side/64
                density = density_reference(folder,source,64//side)
                if side==2:
                    density = np.pad(density,16)
                fields = discrete_reference(density,dx,1.2e-8*grid.UNITS_TIME_S**2/length)
                _,vb,vq = grid.solve_disc(table,table,source,.5,32,r,grid.UNITS_TIME_S,1,dx=dx)
                for field,speed in zip(fields,(vb,vq)):
                    radial,_ = disc_plane_force_components(field,r,dict(source,unit_length_cm=length*side))
                    expected = np.sqrt(np.median(radial,axis=1)*length*r*grid.KPC_CM)/grid.UNITS_TIME_S/1.e5
                    np.testing.assert_allclose(speed,expected,rtol=1.e-10)

    def test_archive_and_matched_mock(self):
        base = Path(__file__).resolve().parents[1]/"results"
        src = base/"ddo154_fixed_source_inputs_20261202"
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            inputs = folder/"inputs"
            inputs.mkdir()
            for name in ("star_profile_code.dat","hi_profile_code.dat","source_contract.json"):
                (inputs/name).symlink_to(src/name)
            (inputs/"thick.json").symlink_to(src/"variants/thick_hi/source_contract.json")
            (inputs/"halo.json").symlink_to(base/"ddo154_photometric_halo_20261203/summary.json")
            def solve(stars,gas,source,ml,n,r,t,w,dx):
                bump = source["gas_exp_scaleheight_code"]+dx+2*n*dx*.01
                return [1.,2.],np.ones(6),np.tile([1.,10**(.5*bump),1.],2)
            with patch.object(grid,"solve_disc",solve),contextlib.redirect_stdout(io.StringIO()):
                grid.run(folder)
            for name,archive in (("uncertainty","feature_uncertainty"),("things","things_feature")):
                (inputs/(name+".json")).symlink_to(base/("ddo154_"+archive+"_20261203")/"summary.json")
            (inputs/"angles.csv").symlink_to(base/"ddo154_littlethings_inputs_20261202/cb1989_table6.csv")
            paired.run(folder)
            pairs = json.loads((folder/"radius_pairs.json").read_text())
            self.assertEqual(len(pairs),144)
            for row in pairs:
                self.assertEqual(set(row["angular"]),{"SPARC","Iorio","THINGS"})
                self.assertEqual(row["sparc_joint"]["status"],"paired")
            with (folder/"changes.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows),36)
            self.assertEqual(len(json.loads((folder/"fields.json").read_text())),16)
            for row in rows:
                self.assertAlmostEqual(float(row["thin_box_shift"]),.01)
                self.assertAlmostEqual(float(row["thick_fine_shift"]),-1/1024)
                self.assertAlmostEqual(float(row["thick_minus_thin_64_512"]),.45/64)
