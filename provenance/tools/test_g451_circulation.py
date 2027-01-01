"""Regression tests for G451 gas circulation and proper radial streaming."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import g451_circulation as circ


def profiles_and_arcs(speeds=(2., 2., 2.), expansion=.25):
    native, arcs = [], []
    for i, v in enumerate(speeds):
        r = 2.**i
        native.append(dict(r_kpc=r, centre_hits=0, max_cell_kpc=.1, vphi_kms=v,
                           vr_kms=0., vr_rms_kms=0., sigma_phi_kms=.5))
        arcs.append(dict(profile="gas", radius_kpc=r, arc_max_cell_kpc=.1,
                         arc_centre_hits=0, circulation_speed=v, rms_proper_radial=expansion*r,
                         sigma_phi=.5, planar_amplitude=.3))
    return dict(selections={"tag": "gas"}, profiles={"gas": dict(rings=native)}), arcs


class Support(unittest.TestCase):
    def test_velocity_integrals(self):
        circ.tests()

    def test_pure_shear_can_mimic_rotation_in_a_dense_sector(self):
        angle = np.arange(128)*circ.TAU/128
        c, s = np.cos(angle), np.sin(angle)
        v = np.column_stack([s, c, 0*c])
        rho = np.exp(5*np.cos(2*angle))
        result = circ.integrate(angle, np.full(len(c), circ.TAU/len(c)), v, rho, 0.)
        self.assertGreater(result["density_speed"], .8)
        self.assertLess(abs(result["circulation_speed"]), 1.e-12)
        self.assertGreater(result["planar_amplitude"], .99)

    def test_expansion_included_once(self):
        profiles, arcs = profiles_and_arcs(expansion=.6)
        result = circ.tagged_support(profiles, arcs, .6)
        self.assertEqual(result["same_sense_pairs_kpc"], [[1., 2.]])
        for sample in ("density_weighted", "circulation"):
            self.assertEqual(result[sample]["samples"][1]["vr_rms_kms"], 1.2)

    def test_two_rings_in_a_synthetic_amr_oct(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"data_00005.h5"
            length = 256.*100*circ.M_PER_KPC
            for model, om in (("l", .315), ("q", .0493017)):
                with circ.h5py.File(path, "w") as f:
                    h = f.create_group('header').attrs
                    h.update(gamma=5/3, levelmin=8, nlevelmax=8, nboundary=0,
                             boxlen=1., nstep_coarse=77, h0=67.36, omega_m=om,
                             omega_b=.0493017, aexp=.025, boxlen_ini=25.)
                    if model == "q":
                        h.update(qumond_force_enabled=1, qumond_source_generation=77)
                    grid = f.create_group("amr/level_8")
                    grid["son_flag"] = np.zeros(8, dtype=int)
                    for axis in (1, 2, 3):
                        grid[f"xg_{axis}"] = [129/256]
                        f[f"gravity/level_8/f_{axis}"] = np.zeros(8)
                    for i in range(1, 6):
                        f[f"hydro/level_8/uold_{i}"] = np.full(8, float(i in (1, 5)))
                (path.parent/"info_00005.txt").write_text(
                    f"aexp=.025\nH0=67.36\nomega_m={om}\nomega_l={1-om}\n"
                    f"omega_k=0\nunit_l={length}\nunit_t={length/1.e10}\nunit_d=1.e-28\nnstep_coarse=77\n")
                rings = [dict(r_kpc=r, vphi_kms=0., vr_kms=0., distinct_cells=n)
                         for r,n in ((.05, 1), (.85, 4))]
                prof = dict(selections={"tag":"gas"}, profiles={"gas":dict(
                    xyz_box=[129.1/256]*3, bulk_kms=[0., 0., 0.],
                    j_kpc_kms=[0., 0., 1.], rings=rings)})
                state = dict(aexp=.025, box_kpc=256., step=77)
                rows = list(circ.measure(path, 'z39', model, state, prof))
                self.assertEqual([r['arc_cells'] for r in rows], [1, 4])
                for row in rows:
                    self.assertGreater(row['arc_centre_hits'], 0)
                    self.assertEqual(row['arc_max_cell_kpc'], 1.)
                    self.assertEqual(row['circulation_speed'], 0.)
                    self.assertAlmostEqual(row['rms_proper_radial'],
                                           circ.snapshot_rate(path, state)*row['radius_kpc'])

    def test_gap_in_angular_coverage(self):
        for key, value in (("arc_centre_hits", 1), ("arc_max_cell_kpc", 1.1),
                           ("circulation_speed", -2.)):
            profiles, arcs = profiles_and_arcs()
            arcs[1][key] = value
            result = circ.tagged_support(profiles, arcs, .25)
            self.assertEqual(result["same_sense_pairs_kpc"], [])
            self.assertEqual(len(result["density_weighted"]["intervals"]), 1)

    def test_sign_and_stability(self):
        profiles, arcs = profiles_and_arcs()
        arcs[0]["planar_amplitude"] = 2.
        result = circ.tagged_support(profiles, arcs, .25)
        reverse = circ.tagged_support(*profiles_and_arcs((-2., -2., -2.)), .25)
        common = circ.shared_support(result, reverse)
        self.assertEqual(common["same_sense_pairs_kpc"], [(1., 2.), (2., 4.)])
        self.assertEqual(common["planar_sign_stable_pairs_kpc"], [(2., 4.)])
        arcs[1]["circulation_speed"] = -1.
        arcs[2]["circulation_speed"] = -1.
        self.assertFalse(circ.tagged_support(profiles, arcs, .25)["same_sense_pairs_kpc"])
        self.assertIsNone(circ.shared_support(None, reverse))

    def test_reversal_breaks_extent(self):
        result = circ.tagged_support(*profiles_and_arcs((2., -2., -2.)), .25)
        self.assertEqual(result["same_sense_pairs_kpc"], [[2., 4.]])

    def test_wrong_radii(self):
        profiles, arcs = profiles_and_arcs()
        arcs[0]["radius_kpc"] = .5
        with self.assertRaises(ValueError):
            circ.tagged_support(profiles, arcs, .25)

    def test_wrong_solver_or_policy(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            nml, policy = path/"effective.nml", path/"policy.json"
            policy.write_text('{"hydro_transport":"llf_sonic_minmod"}')
            nml.write_text("riemann='llf'\nslope_type=9\n")
            circ.check_transport(path)
            for text in ("riemann='hllc'\nslope_type=9\n", "riemann='llf'\nslope_type=1\n",
                         "! riemann='llf'\nslope_type=9\n"):
                nml.write_text(text)
                with self.assertRaises(ValueError):
                    circ.check_transport(path)
            nml.write_text("riemann='llf'\nslope_type=9\n")
            policy.write_text("{}")
            with self.assertRaises(ValueError):
                circ.check_transport(path)

    def test_unresolved_first_frame_and_wrong_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            rows = {model: dict(checkpoint=model, region=dict(aexp=.011699877790578905),
                                gas_streaming=dict(status="unresolved_spin", reason="test"))
                    for model in ("l", "q")}
            (path/"report.json").write_text(json.dumps(dict(stage="first", models=rows)))
            _, gas = circ.input_profiles(path, "first", "l", "q")
            self.assertEqual(gas["q"]["status"], "unresolved_spin")
            with self.assertRaises(ValueError):
                circ.input_profiles(path, "first", "q", "l")

    def test_z39_refuses_other_epochs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            rows = {m: dict(aexp=.025) for m in ("l", "q")}
            (path/"measurements.json").write_text('{"centre_rings":{}}')
            for scale in (.025, .02):
                rows["l"]["aexp"] = scale
                (path/"report.json").write_text(json.dumps(dict(stage="z39", models=rows)))
                if scale == .025:
                    self.assertEqual(circ.input_profiles(path, "z39", "l", "q")[0], rows)
                else:
                    with self.assertRaises(AssertionError):
                        circ.input_profiles(path, "z39", "l", "q")


if __name__ == "__main__":
    unittest.main()
