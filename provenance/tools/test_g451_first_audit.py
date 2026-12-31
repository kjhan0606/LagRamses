"""Exercise the G451 first-step gate using the verified L12 receipts."""
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from g451_first_audit import audit, check_reader_deck, check_reader_memory
from g451_reader_inputs import allocation, deck


BASE = Path("/gpfs/kjhan/RAR_QUMOND")
RECEIPT = BASE / "analysis/zoom_first_mass_1801836"
RUNS = {model: BASE / "runs" / f"g451_first_{model}_{job}"
        for model, job in (("l", 1801736), ("q", 1801737))}
DONORS = {model: BASE / "runs" / f"peak_qpp_p3_epoch_{model}_{job}" / "effective.nml"
          for model, job in (("l", 1793175), ("q", 1793174))}


class G451FirstAudit(unittest.TestCase):
    def test_legacy_mass_and_force_receipts(self):
        for model, run in RUNS.items():
            with self.subTest(model=model):
                check_reader_deck(run / "effective.nml", finest=12)
                expected = json.loads((RECEIPT / f"{model}.json").read_text())
                self.assertEqual(audit(model, run=run), expected)

    def test_l13_level_coverage(self):
        capacities = allocation({"octs": 42_000_000, "cdm": 310_000_000})
        for model, donor in DONORS.items():
            with self.subTest(model=model), TemporaryDirectory() as name:
                path = Path(name) / "effective.nml"
                text = deck(donor, model, finest=13, capacity=capacities[model])
                path.write_text(text)
                check_reader_deck(path, finest=13)
                path.write_text(text.replace("ic13", "ic12"))
                with self.assertRaises(AssertionError):
                    check_reader_deck(path, finest=13)

    def test_l13_mass_after_first_step(self):
        endpoints = {"l": "after_cooling", "q": "after_native_birth"}
        for model, archive in RUNS.items():
            with self.subTest(model=model), TemporaryDirectory() as name:
                run = Path(name)
                capacity = json.loads((archive / "capacity.json").read_text())
                capacity["initial_ic_levels"] = [8, 13]
                (run / "capacity.json").write_text(json.dumps(capacity))
                source_log = (archive / "rank_0.log").read_text()
                log = run / "rank_0.log"
                log.write_text(source_log)
                budget = json.loads((RECEIPT / f"{model}.json").read_text())["tagged_gas"]
                with patch("g451_first_audit.tagged_gas", side_effect=lambda *_: budget.copy()) as mass:
                    result = audit(model, run=run)
                    mass.assert_called_once_with(run, model, 13, 25)
                    self.assertEqual(result["finest_ic_level"], 13)
                    self.assertGreater(result["final_aexp"], 0.01)
                    self.assertLess(abs(result["relative_baryon_mass_change"]), 1e-9)
                    self.assertEqual((result["final_stars"], result["final_sinks"]), (0, 0))
                    tag = r"RAR_GLOBAL_INVENTORY_V1\s*" + endpoints[model]
                    pattern = rf"({tag} +[^\n]+\n\s*\d+\s+)\S+"
                    changed, count = re.subn(pattern, r"\g<1>2.0", source_log, count=1)
                    self.assertEqual(count, 1)
                    log.write_text(changed)
                    with self.assertRaises(AssertionError):
                        audit(model, run=run)

    def test_l13_memory_keeps_model_specific_headroom(self):
        capacity = {"initial_lcdm_hierarchy": {"octs": 42_000_000}}
        lcdm = check_reader_memory(capacity, "l", 32, 16 * 1024)
        qumond = check_reader_memory(capacity, "q", 64, 24 * 1024)
        self.assertEqual(lcdm["predicted_mesh_leaves"], 294_000_001)
        self.assertEqual((lcdm["reference_job"], qumond["reference_job"]), (1801736, 1801737))
        self.assertGreater(qumond["minimum_gib_with_headroom"], lcdm["requested_gib"])
        with self.assertRaisesRegex(ValueError, "below the first-step forecast"):
            check_reader_memory(capacity, "q", 64, 8 * 1024)


if __name__ == "__main__":
    unittest.main()
