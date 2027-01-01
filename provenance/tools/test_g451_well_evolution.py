"""Synthetic checks for G451 escape energies and restart receipts."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from g451_well_evolution import budget, evaluate
from g451_well_register import dependency, resolve, REVISION
from test_g451_well_resolution import result


def artificial(phase):
    sample = result(phase)
    for key, record in sample["samples"].items():
        for p in record["peaks"]:
            p["status"] = "below_criterion"
            p["radii"] = []
            for radius in (8, 12):
                first = phase == "epoch"
                b, h, k = (1., 4., 2.) if first else (2., 2.5, 3.)
                p["radii"].append(dict(half_width_cells=radius, centre_kinetic_km2_s2=k,
                    centre_enthalpy_km2_s2=h, barrier_peculiar_km2_s2=b, barrier_proper_km2_s2=b+1,
                    core_mass_fraction=0., core_dilation_over_H=1., centre_margin_km2_s2=b-(h+k),
                    qualifies=False, bulk_peculiar_kms=[0., 0., 0.]))
    return sample


class Energies(unittest.TestCase):
    def test_still_unconfined(self):
        a, b = artificial("epoch"), artificial("z71")
        original = json.dumps(a)
        report = evaluate(a, b)
        self.assertEqual(json.dumps(a), original)
        self.assertFalse(report["models"]["l"]["saved_force_synchronized"])
        self.assertTrue(report["models"]["q"]["saved_force_synchronized"])
        for model in "lq":
            site, = report["models"][model]["sites"]
            self.assertEqual(site["sign_across_apertures_and_levels"], "increased")
            for level in site["by_resolution"].values():
                for row in level:
                    self.assertEqual(row["contributions"], dict(barrier=1., enthalpy=1.5, kinetic=-1.))
                    self.assertEqual(row["margin_change"], 1.5)
                    self.assertFalse(row["second"]["central_pass"])
        json.dumps(report, allow_nan=False)

    def test_aperture_disagreement(self):
        a, b = artificial("epoch"), artificial("z71")
        p = b["samples"]["q13"]["peaks"][0]
        p["radii"][1].update(barrier_proper_km2_s2=0., centre_margin_km2_s2=-5.5)
        report = evaluate(a, b)
        self.assertEqual(report["models"]["q"]["sites"][0]["sign_across_apertures_and_levels"], "mixed_or_zero")
        p["status"] = "insufficient_coverage"
        self.assertEqual(evaluate(a, b)["models"]["q"]["status"], "no_unambiguous_common_track")

    def test_inconsistent_margin(self):
        row = artificial("epoch")["samples"]["q12"]["peaks"][0]["radii"][0]
        row["centre_margin_km2_s2"] = -6
        with self.assertRaises(AssertionError):
            budget(row)


class Registration(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.folder = self.root/"g451_ic_resolution_register-z71_1919919"
        self.folder.mkdir()

    def stage(self, marker, fields):
        (self.folder/"COMPLETE").write_text("G451_IC_RESOLUTION_"+marker+"\n")
        products = {"revision.txt":REVISION, "analysis_job.txt":"200", "prerequisites.txt":fields}
        contents = ""
        for name, text in products.items():
            data = (text+"\n").encode()
            (self.folder/name).write_bytes(data)
            contents += hashlib.sha256(data).hexdigest()+"  "+name+"\n"
        (self.folder/"artifacts.sha256").write_text(contents)
        return self.read()

    def read(self):
        return resolve(self.root, "1919919", "1919917")

    def test_registration(self):
        row = self.stage("Z71_SUBMITTED", "1914681\n41\n42\n43\n44\n1919919:41:42:44")
        self.assertEqual((row["action"], row["job"]), ("measure", "200"))
        (self.folder/"analysis_job.txt").write_text("201\n")
        with self.assertRaises(ValueError):
            self.read()

    def test_partial_and_review(self):
        row = self.stage("Z71_FOLLOWS_RESTART", "1914681\n1919454\n1919917\n99\n1919919:99")
        self.assertEqual((row["action"], row["high"]), ("follow", "99"))
        with self.assertRaises(ValueError):
            self.stage("Z71_FOLLOWS_RESTART", "1914681\n1919454\n1919917\n99\n1919919:98")
        self.assertEqual(self.stage("AWAITS_Z71_OUTPUTS", "")["action"], "review")

    def test_scheduler(self):
        base = "200|rar-g451-ic-resolution-z71-compare|"
        for state, expected in (("PENDING|0:0", "300:200"), ("COMPLETED|0:0", "300")):
            self.assertEqual(dependency(base+state, "200", "measure", "300"), expected)
        for line in ("", base+"CANCELLED|0:0", base+"COMPLETED|1:0", "200|unrelated|PENDING|0:0"):
            with self.assertRaises(ValueError):
                dependency(line, "200", "measure", "300")
