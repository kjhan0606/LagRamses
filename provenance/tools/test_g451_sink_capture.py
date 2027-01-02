"""Check the capture ledger against the G451 restart populations."""

from contextlib import chdir
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py

from g451_l13_restart import audit
from g451_population import production, sink_captures
from test_g451_sink_capacity import write_output

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "patch" / "lagRamses" / "aux"))
from test_validate_smbh_capture_ledger import binary_rows


def event(step, aexp, *, retired=7, survivor=9):
    rows = binary_rows(f"{step}-1-{min(retired, survivor)}-{max(retired, survivor)}-2")
    rows[0].update(nstep_coarse=step, aexp=aexp, primary_sink_id=survivor)
    rows[1].update(sink_id=retired, primary_sink_id=survivor)
    rows[2].update(sink_id=survivor, primary_sink_id=survivor)
    rows[3].update(sink_id_1=retired, sink_id_2=survivor)
    return rows


class SinkCapture(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.ledger = Path(folder.name) / "smbh_capture_ledger_v1.jsonl"
        self.before = dict(step=10, aexp=0.02, sink_ids=[7, 9], sink_serial=9)
        self.after = dict(step=15, aexp=0.025, sink_ids=[9], sink_serial=9)

    def write(self, rows):
        self.ledger.write_text("".join(json.dumps(row) + "\n" for row in rows))

    def test_deduplicates_capture_and_accepts_the_survivor(self):
        rows = event(11, 0.022)
        self.write(rows + rows)
        result = sink_captures(self.before, self.after, self.ledger)
        self.assertEqual(result["events"], [
            dict(uid="11-1-7-9-2", step=11, aexp=0.022, survivor=9, members=[7, 9])
        ])
        self.assertEqual(result["new_sink_ids"], [])
        self.assertEqual(len(result["ledger_sha256"]), 64)

    def test_reconciles_successive_captures(self):
        self.before.update(sink_ids=[7, 9, 11], sink_serial=11)
        self.after.update(sink_ids=[11], sink_serial=11)
        self.write(event(11, 0.021) + event(13, 0.023, retired=9, survivor=11))
        result = sink_captures(self.before, self.after, self.ledger)
        self.assertEqual([row["survivor"] for row in result["events"]], [9, 11])

    def test_tracks_a_birth_retired_between_outputs(self):
        self.before.update(sink_ids=[9])
        self.after.update(sink_serial=10)
        self.write(event(11, 0.022, retired=10, survivor=9))
        result = sink_captures(self.before, self.after, self.ledger)
        self.assertEqual(result["new_sink_ids"], [10])

    def test_missing_or_incomplete_capture_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "live black hole IDs"):
            sink_captures(self.before, self.after, self.ledger)
        self.write(event(11, 0.022)[:-1])
        with self.assertRaisesRegex(ValueError, "incomplete event"):
            sink_captures(self.before, self.after, self.ledger)

    def test_capture_after_the_saved_coarse_step_cannot_explain_loss(self):
        self.write(event(15, 0.025))
        with self.assertRaisesRegex(ValueError, "live black hole IDs"):
            sink_captures(self.before, self.after, self.ledger)

    def test_rejects_reuse_of_a_retired_sink_and_an_inconsistent_epoch(self):
        self.write(event(11, 0.021) + event(13, 0.023))
        with self.assertRaisesRegex(ValueError, "repeats a retired member"):
            sink_captures(self.before, self.after, self.ledger)
        self.write(event(11, 0.026))
        with self.assertRaisesRegex(ValueError, "outside the checkpoint interval"):
            sink_captures(self.before, self.after, self.ledger)

    def test_fixed_layout_capture_and_mode(self):
        child = self.ledger.parent
        parent = child / "parent"
        first = write_output(parent, 1, 8, 2)
        last = write_output(child, 2, 8, 1)
        (child / "rank_0.log").touch()
        with h5py.File(last, "r+") as f:
            f["sinks"].attrs["nindsink"] = 2
            f["sinks/idsink"][0] = 2
            f["header"].attrs["qumond_source_mode"] = 127
        with chdir(child):
            with self.assertRaisesRegex(ValueError, "live black hole IDs"):
                production("q", first, last, "1", parent)
            self.write(event(1, .01, retired=1, survivor=2))
            with self.assertRaisesRegex(ValueError, "unexpected QUMOND"):
                production("q", first, last, "1", parent)
            with h5py.File(last, "r+") as f:
                f["header"].attrs["qumond_source_mode"] = 255
            report = production("q", first, last, "1", parent)
            self.assertEqual(report["after"]["sink_ids"], [2])
            self.assertEqual(report["sink_captures"]["events"][0]["members"], [1, 2])
            self.assertEqual(report["sink_captures"]["ledger_sha256"],
                             hashlib.sha256(self.ledger.read_bytes()).hexdigest())

    def test_no_capture_requires_complete_birth_inventory(self):
        child = self.ledger.parent
        parent = child / "parent"
        first = write_output(parent, 1, 8, 1)
        last = write_output(child, 2, 8, 2)
        (child / "rank_0.log").touch()
        with chdir(child):
            report = production("q", first, last, "1", parent)
            self.assertEqual(report["sink_captures"], dict(ledger_sha256=None, new_sink_ids=[2], events=[]))
            with h5py.File(last, "r+") as f:
                f["sinks"].attrs["nindsink"] = 3
            with self.assertRaisesRegex(ValueError, "serial and observed births"):
                production("q", first, last, "1", parent)

    def test_dangling_link_is_not_an_empty_interval(self):
        self.ledger.symlink_to("missing-ledger")
        with self.assertRaisesRegex(ValueError, "invalid sink capture ledger path"):
            sink_captures(self.before, self.before, self.ledger)

    def test_l13_audit_requires_evidence_for_the_missing_checkpoint_id(self):
        child = self.ledger.parent
        parent = child / "parent"
        write_output(parent, 1, 8, 2)
        path = write_output(child, 2, 8, 1)
        (child / "rank_0.log").touch()
        with h5py.File(path, "r+") as snapshot:
            snapshot["sinks"].attrs["nindsink"] = 2
            snapshot["sinks/idsink"][0] = 2
        policy = dict(ranks=1, expected_cdm=0, nstepmax=2, sink_capacity=8)
        # The fixture omits the stellar table and physical unit data.
        with patch("g451_l13_restart.check_snapshot"), patch("g451_l13_restart.stellar_budget"):
            with self.assertRaisesRegex(ValueError, "live black hole IDs"):
                audit("l", parent, path, child, policy)
            self.write(event(1, .01, retired=1, survivor=2))
            population = audit("l", parent, path, child, policy)["population"]
        self.assertEqual(population["after"]["sink_ids"], [2])
        self.assertEqual(population["sink_captures"]["events"][0]["members"], [1, 2])


if __name__ == "__main__":
    unittest.main()
