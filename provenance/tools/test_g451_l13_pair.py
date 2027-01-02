"""Exercise the initial CDM ledger used by the L13 galaxy comparison."""
from contextlib import chdir
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_l13_pair import EPOCH, STAGE, analyse
from g451_rar_epoch import L13_RADII_KPC
from g451_resolution import SAMPLING_RADII, cdm_mass, density_factor, initial_cdm_ledger
from g451_rotation_extent import stellar_frame_readiness
from g451_sf_coverage import BirthCoverage, ZONES


class InitialLedger(unittest.TestCase):
    def test_level_13_mass_classes_and_identity_order(self):
        counts = {str(level): 0 for level in range(8, 14)}
        counts.update({"12": 1, "13": 2})
        hierarchy = dict(cdm=3, finest=13, cdm_by_level=counts)
        light = cdm_mass(.315, .0493017, 13)
        heavy = cdm_mass(.315, .0493017, 12)
        with TemporaryDirectory() as folder:
            path = Path(folder) / "sample.h5"
            with h5py.File(path, "w") as f:
                f.create_group("header").attrs.update(omega_m=.315, omega_b=.0493017)
                p = f.create_group("particles")
                p.attrs["npart_total"] = 5
                p["identity"] = np.array([3, -1, 1, 5, 2], dtype="<i8")
                p["mass"] = [light, 1., heavy, 1., light]
                p["ptypep"] = [0, 2, 0, 1, 0]
            report = initial_cdm_ledger(path, hierarchy)
            self.assertEqual(report["finest_level"], 13)
            self.assertEqual(report["position"]["lightest"]["count"], 2)
            self.assertEqual(report["mass_by_id_sha256"],
                             hashlib.sha256(np.array([heavy, light, light], dtype="<f8")).hexdigest())

            with h5py.File(path, "r+") as f:
                f["particles/identity"][0] = 2
            with self.assertRaisesRegex(AssertionError, "Missing or duplicate"):
                initial_cdm_ledger(path, hierarchy)
            with h5py.File(path, "r+") as f:
                f["particles/identity"][0] = 3
                f["particles/mass"][0] = heavy
            with self.assertRaises(AssertionError):
                initial_cdm_ledger(path, hierarchy)

    def test_resolution_uses_the_same_stellar_centre_as_rar(self):
        for stage, epoch, decision in ((STAGE, EPOCH, "continue_hydro"),
                                       ("l13-z0", 1., "present_epoch_without_comparable_rotation")):
            with self.subTest(stage=stage):
                self.check_stellar_centre(stage, epoch, decision)

    def check_stellar_centre(self, stage, epoch, decision):
        centre = dict(first_star_id=9, stars=5, centre_box=[.98, .12, .45])
        cohort = dict(finest_level=13, count=3, lightest_mass=1.e-12)
        rar = dict(stage=stage, aexp=epoch, proper_radii_kpc=[1., 2., 3.], common_streaming_rings=[],
                   models={"l": dict(selected=centre, group=centre, rings=[dict(radius_kpc=r, vphi_kms=0.) for r in (1., 2., 3.)],
                                     hubble_kms_per_kpc=8.),
                           "q": dict(rings=[], hubble_kms_per_kpc=3.)})

        def region(path, model, ids, masks, lookup, *, coverage_ic_level):
            self.assertEqual(coverage_ic_level, 13)
            return np.ones(2), np.full(2, .5), dict(
                aexp=epoch, active_stars=5 if model == "l" else 0,
                birth_coverage=dict(cuts=dict(eligible=3 if model == "l" else 0)))

        with TemporaryDirectory() as folder, chdir(folder):
            paths = {}
            for model in "lq":
                path = Path(folder) / model / "output_00003" / "data_00003.h5"
                path.parent.mkdir(parents=True)
                (path.parents[1] / "summary.json").write_text('{"sinks": 0}')
                paths[model] = path
            capacity = dict(target="g451", initial_ic_levels=[8, 13],
                            initial_lcdm_hierarchy=dict(finest=13))
            mask = np.ones(2, dtype=bool)
            with (patch("g451_l13_pair.initial_cdm_ledger", return_value=cohort),
                  patch("g451_l13_pair.registration", return_value=(np.arange(2), {"full": mask}, None)),
                  patch("g451_l13_pair.region_measure", side_effect=region),
                  patch("g451_l13_pair.paired_epoch", return_value=rar) as epoch_report,
                  patch("g451_l13_pair.measure_branch", return_value={"status": "unresolved_spin"}) as streaming,
                  patch("g451_l13_pair.measure", return_value={}) as census):
                analyse(paths, paths["l"], capacity, stage=stage)
            self.assertEqual(epoch_report.call_args.kwargs["radii"], L13_RADII_KPC)
            self.assertEqual(L13_RADII_KPC[-1], 20.87)
            self.assertEqual(SAMPLING_RADII, L13_RADII_KPC)
            self.assertEqual({args[1] for args, _ in census.call_args_list}, {"l", "q"})
            for args, options in census.call_args_list:
                model = args[1]
                self.assertEqual(args[:2], (paths[model], model))
                self.assertEqual(args[3]["finest_level"], 13)
                self.assertEqual(options["sample_radii"], (1., 2., 3.))
                self.assertEqual(options["association"], centre if model == "l" else None)
            for args, options in streaming.call_args_list:
                self.assertEqual(options["hubble_kms_per_kpc"], rar["models"][args[1]]["hubble_kms_per_kpc"])
            self.assertTrue(json.loads(Path("resolution.json").read_text())["verified_rar_report"])
            row = json.loads(Path("report.json").read_text())["models"]
            self.assertEqual([row[m]["birth_coverage"]["cuts"]["eligible"] for m in "lq"], [3, 0])
            review = json.loads(Path("rotation_review.json").read_text())
            self.assertEqual(review["decision"], decision)
            self.assertFalse(review["candidate_intervals_proper_kpc"])
            gas = json.loads(Path("gas_streaming.json").read_text())
            self.assertIsNone(gas["common_tagged_streaming_samples_proper_kpc"])


class ComparisonReadiness(unittest.TestCase):
    def test_rotation_needs_adjacent_rings_and_a_resolved_stellar_centre(self):
        epoch = 1 / 30
        stage = "l13-z29"
        centres = {"l": [.12, .25, .38], "q": [.14, .26, .41]}
        groups = {model: dict(stars=30, first_star_id=2, centre_box=centre)
                  for model, centre in centres.items()}
        radii = [1., 2., 3.]
        models = {
            model: dict(selected=groups[model], rings=[dict(radius_kpc=radius, vphi_kms=speed)
                        for radius, speed in zip(radii, velocities)])
            for model, velocities in (("l", [23., 25., -21.]), ("q", [-24., -27., -29.]))
        }
        report = dict(stage=stage, aexp=epoch, proper_radii_kpc=radii, models=models,
                      common_streaming_rings=[dict(radius_kpc=r) for r in radii])
        resolved = {model: dict(aexp=epoch, stellar_association=group) for model, group in groups.items()}
        count = dict(centre_box=centres["l"], status="radius_bracketed", finest_cdm_target=1_000_000,
                     fine_cdm_count_bounds=[999_999, 1_000_020])
        resolved["l"]["overdensity_at_stellar_centre"] = count
        census = dict(stage=stage, z=29, verified_rar_report=True, models=resolved)

        review = stellar_frame_readiness(report, census)
        self.assertEqual(review["candidate_intervals_proper_kpc"], [[1., 2.]])
        self.assertEqual(review["decision"], "continue_hydro")
        count["fine_cdm_count_bounds"][0] = 1_000_000
        self.assertEqual(stellar_frame_readiness(report, census)["decision"], "compare_stellar_frame_curves")
        count["centre_box"] = centres["q"]
        with self.assertRaisesRegex(ValueError, "at the selected centre"):
            stellar_frame_readiness(report, census)

        count["centre_box"] = centres["l"]
        rounded = np.nextafter(1., 2.)
        report.update(stage="l13-z0", aexp=rounded)
        census.update(stage="l13-z0", z=0.)
        for branch in resolved.values():
            branch["aexp"] = rounded
        self.assertEqual(stellar_frame_readiness(report, census)["decision"], "compare_stellar_frame_curves")
        self.assertAlmostEqual(density_factor(rounded, .315, .685, 0.), 200. / .315)
        with self.assertRaises(AssertionError):
            density_factor(1.001, .315, .685, 0.)


class BirthMaskCoverage(unittest.TestCase):
    def qumond(self, first=13, a=.025):
        with TemporaryDirectory() as folder:
            run = Path(folder)
            out = run / "output_00005"
            out.mkdir()
            coeff = "262144.,32768.,4096.,512.,64.,8*8." if first == 13 else "32768.,4096.,512.,64.,9*8."
            (run / "effective.nml").write_text(
                "n_star=1\n del_star=200\n m_star=.1\n f_w=0\n gamma=1.666666666666667\n"
                "rar_birth_level=20\n rar_birth_cut=.5\n eps_star=.01\n"
                "rar_composite_birth=.true.\n rar_early_gas_refine=.true.\n"
                "sf_virial=.false.\n pressure_fix=.false.\n cooling=.true.\n m_refine=" + coeff + "\n")
            (out / "info_00005.txt").write_text("unit_l=1e24\n unit_t=1e16\n unit_d=1e-25\n")
            header = dict(aexp=a, omega_m=.0493017, omega_b=.0493017,
                          mass_sph=8.**(-first), qumond_initial_particle_level=first)
            return BirthCoverage(out / "data_00005.h5", "q", header, first)

    def test_whole_box_and_fixed_region_count_every_level20_cell(self):
        c = self.qumond()
        fixed = 2015
        # Preload the uniform background, then refine one L8 cell outside
        # the target. The L18 and L19 leaves leave 49 octs at L20.
        for i, n in [(0, 256**3-fixed-1), (2, fixed)]:
            c.bins[i].update(leaves=n, mass_code=n/256**3)
            c.volume_units[i] = n * 8**12
        counts = [7]*9 + [1, 7, 392]
        old = (256**3-fixed-1)/256**3
        for level, n in enumerate(counts, 9):
            old += n / 8**level
            c.add(level, np.zeros((n, 3)), np.zeros(n, bool), np.ones(n),
                  np.zeros(n), {}, slice(None), np.arange(n))
        self.assertNotEqual(old + fixed/256**3, 1.)
        summary = dict(leaves=256**3-1+sum(counts), tagged_leaves=0,
                       gas_mass_box=1., model="q", step=9)
        result = c.report(summary, fixed)
        self.assertEqual(result["zones"]["outside_untagged"]["volume"], 1-fixed/256**3)
        for delta in (-1, 1):
            c.volume_units[0] += delta
            with self.assertRaisesRegex(ValueError, "volume"):
                c.report(summary, fixed)
            c.volume_units[2] -= delta
            with self.assertRaisesRegex(ValueError, "volume"):
                c.report(summary, fixed)
            c.volume_units[2] += delta
            c.volume_units[0] -= delta

    def test_cooling_and_tagged_gas_refinement(self):
        for first in (12, 13):
            c = self.qumond(first)
            row = c.parents[19]
            self.assertFalse(c.parents[first]["cooling_holdback"])
            self.assertTrue(row["cooling_holdback"])
            self.assertFalse(self.qumond(first, 1.).parents[19]["cooling_holdback"])
            self.assertIsNone(row["peak_tagged_gas_over_threshold"])
            cut = 8 * c.sph * 8**19
            rho = np.array([cut, np.nextafter(cut, 0.), cut*2])
            gas = {f"uold_{i}": np.zeros(3) for i in (2, 3, 4)}
            gas["uold_5"] = rho * 1e4 / c.tunit
            c.add(19, np.zeros((3, 3)), np.ones(3, bool), rho,
                  np.array([.51, .75, .5]), gas, slice(None), np.arange(3))
            self.assertEqual(row["tagged_leaves"], 2)
            self.assertEqual(row["tagged_at_mass_cut"], 1)
            self.assertEqual(row["untagged_at_mass_cut"], 1)
            self.assertEqual(row["peak_tagged_gas_over_threshold"], 1.)
            self.assertAlmostEqual(row["gas_threshold_nh_cm3"] / c.refinement()["birth_mass_floor_nh_cm3"], 5.)
            self.assertTrue(all(p["leaves"] == 0 for k, p in c.parents.items() if k != 19))

    def test_uses_l13_event_mass_and_partitions_dense_cool_gas(self):
        om, ob = .315, .0493017
        with TemporaryDirectory() as folder:
            run = Path(folder)
            out = run / "output_00001"
            out.mkdir()
            (run / "effective.nml").write_text(
                "n_star=1\n del_star=200\n m_star=.1\n f_w=0\n gamma=1.666666666666667\n"
                "rar_birth_level=20\n rar_birth_cut=.5\n eps_star=.01\n"
                "rar_adaptive_birth=.true.\n rar_early_gas_refine=.true.\n"
                "sf_virial=.false.\n pressure_fix=.false.\n"
                "cooling=.true.\n m_refine=100*8.0d0\n")
            (out / "info_00001.txt").write_text("unit_l=1e24\n unit_t=1e16\n unit_d=1e-25\n")
            header = dict(aexp=EPOCH, omega_m=om, omega_b=ob, mass_sph=ob / om * 8.**(-13))
            snapshot = out / "data_00001.h5"
            with self.assertRaises(AssertionError):
                BirthCoverage(snapshot, "l", header, 12)
            for level in (19, 20):
                with self.subTest(level=level):
                    result = BirthCoverage(snapshot, "l", header, 13)
                    threshold = result.limit / result.nunit
                    minimum = result.minimum_gas_code * 8**level
                    self.assertGreater(minimum, 2 * threshold)
                    high = 2 * minimum
                    density = np.array([high, high, high, threshold, 2 * threshold, high])
                    tracer = np.array([.75, .5, .25, .75, .75, .25])
                    inside = np.array([True, True, False, False, False, False])
                    temperature = np.array([1.e4, 1.e4, 3.e4, 1.e4, 1.e4, 1.e4])
                    gas = {f"uold_{i}": np.zeros(6) for i in (2, 3, 4)}
                    gas["uold_5"] = density * temperature / result.tunit
                    result.add(level, np.zeros((6, 3)), inside, density, tracer, gas,
                               slice(None), np.arange(6))
                    zones = {zone: row["counts"] for zone, row in zip(ZONES, result.bins, strict=True)}
                    self.assertEqual(sum(row["dense"] for row in zones.values()), 5)
                    self.assertEqual(sum(row["sufficient_mass"] for row in zones.values()), 3)
                    self.assertEqual(zones["outside_tagged"]["sufficient_mass"], 0)
                    if level == 19:
                        self.assertEqual(zones["inside_tagged"]["only_level_veto"], 1)
                        self.assertEqual(zones["outside_untagged"]["both_veto"], 1)
                    else:
                        self.assertEqual(zones["inside_tagged"]["eligible"], 1)
                        self.assertEqual(zones["inside_untagged"]["only_tracer_veto"], 1)
                        self.assertEqual(zones["outside_untagged"]["only_tracer_veto"], 1)


if __name__ == "__main__":
    unittest.main()
