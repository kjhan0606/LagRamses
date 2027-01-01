"""Reanalyse synthetic direct sightlines without simulation files."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_joint_rar import joint_intervals, replay_sense
from test_g451_first_rar_observer import digest, receipt
from test_g451_joint_rar import fixture


class ReplaySense(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        root = self.base / "analysis"
        self.directory = root / "g451_joint_measure_104"
        self.high = root / "g451_l13_z3_projected_102/projected_rotation.json"
        compare = root / "g451_ic_resolution_compare-z3_103/comparison.json"
        resolution, sky, particles = fixture()
        for k in ("l12", "l13"):
            resolution["profiles"][k]["stage"] = sky[k]["stage"] = f"{k}-z3"
        for row in sky["l13"]["models"]["q"]["views"][0]["rings"]:
            row["projected_kms"] *= -1
        for path, data in ((compare, dict(stellar_rar_resolution=resolution)), (self.high, sky["l13"])):
            path.parent.mkdir(parents=True)
            path.write_text(json.dumps(data))
        record = dict(status="ready", epoch="z3", projected_job="102", comparison_job="103",
                      evidence={str(path): digest(path) for path in (compare, self.high)})
        joint = joint_intervals(resolution, sky, particles)
        joint.update(epoch="z3", aexp=.25, particle_profiles=particles)
        self.expected = joint["intervals"][0].pop("rotation_sense_test")
        self.products = {"observed.json": record, "verified.json": record, "joint.json": joint,
                         "projected-l12.json": sky["l12"]}
        self.seal()

    def seal(self):
        receipt(self.directory, "G451_JOINT_RAR_VERIFIED measure ready", **self.products)

    def test_missing_primary_stays_missing(self):
        result = replay_sense(self.base, "104")
        self.assertEqual(result["status"], "no_shared_projected_inclination")
        interval, = result["intervals"]
        self.assertEqual(interval["rotation_sense_test"], self.expected)
        self.assertEqual(self.expected[0]["either_sense_direction"], "q_above_l")
        json.dumps(result, allow_nan=False)

    def test_changed_parent(self):
        self.high.write_text("{}")
        with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
            replay_sense(self.base, "104")

    def test_changed_primary(self):
        self.products["joint.json"]["intervals"][0]["views"] = [{}]
        self.seal()
        with self.assertRaisesRegex(ValueError, "primary sightlines"):
            replay_sense(self.base, "104")
