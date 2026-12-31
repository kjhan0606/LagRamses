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
from g451_resolution import cdm_mass, initial_cdm_ledger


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
        centre = dict(first_star_id=9, stars=5, centre_box=[.98, .12, .45])
        cohort = dict(finest_level=13, count=3, lightest_mass=1.e-12)
        rar = dict(stage=STAGE, aexp=EPOCH, models={"l": dict(selected=centre, group=centre), "q": {}})

        def region(path, model, ids, masks, lookup):
            return np.ones(2), np.full(2, .5), dict(aexp=EPOCH, active_stars=5 if model == "l" else 0)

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
                  patch("g451_l13_pair.paired_epoch", return_value=rar),
                  patch("g451_l13_pair.measure_branch", return_value={"status": "unresolved_spin"}),
                  patch("g451_l13_pair.measure", return_value={}) as census):
                analyse(paths, paths["l"], capacity)
            self.assertEqual({args[1] for args, _ in census.call_args_list}, {"l", "q"})
            for args, options in census.call_args_list:
                model = args[1]
                self.assertEqual(args[:2], (paths[model], model))
                self.assertEqual(args[3]["finest_level"], 13)
                self.assertEqual(options["association"], centre if model == "l" else None)
            self.assertTrue(json.loads(Path("resolution.json").read_text())["verified_rar_report"])
            gas = json.loads(Path("gas_streaming.json").read_text())
            self.assertIsNone(gas["common_tagged_streaming_samples_proper_kpc"])


if __name__ == "__main__":
    unittest.main()
