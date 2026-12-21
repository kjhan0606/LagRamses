"""Check the next fixed-redshift decks with archived z=39 inputs and example counters."""
import json
import os
from pathlib import Path
import tempfile
import unittest

from zoom_resume import prepare


FIXTURE = Path(__file__).resolve().parents[1] / "results/g451_z39_1804886"


class Redshift29Restart(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        start = Path.cwd()
        self.addCleanup(os.chdir, start)
        os.chdir(scratch.name)
        self.partner = Path("partner.json")
        self.partner.write_text(json.dumps(dict(model="q", step=779, aexp=1/40)))

    def parent(self, model):
        parent = Path(model)
        (parent / "output_00005").mkdir(parents=True)
        # prepare checks file size. Native field restoration is a separate runtime check.
        (parent / "output_00005/data_00005.h5").write_bytes(b"test")
        (parent / "effective.nml").write_bytes((FIXTURE/f"{model}_control.nml").read_bytes())
        start, end = (621, 779) if model == "q" else (690, 905)
        (parent / "summary.json").write_text(json.dumps(
            dict(model=model, step=end, aexp=1/40, checkpoint_bytes=4)))
        (parent / "policy.json").write_text(json.dumps(
            dict(start_step=start, noutput=1, scheduled_aout=1/40)))
        return parent

    def test_both_models_change_only_restart_step_cap_and_epoch(self):
        for model in ("q", "l"):
            parent = self.parent(model)
            policy = prepare(model, parent, self.partner if model == "l" else None, 5, 1/30)
            old = (parent/"effective.nml").read_text().splitlines()
            new = Path("effective.nml").read_text().splitlines()
            self.assertEqual(len(old), len(new))
            edits = {a.split("=")[0].strip(): b.split("=")[1].strip()
                     for a,b in zip(old,new) if a != b}
            self.assertEqual(edits, dict(nrestart="5", nstepmax=str(policy["start_step"]+512),
                                         aout=format(1/30, ".17g")))
            self.assertEqual((policy["expected_new_dumps"], policy["expected_backups"]), (1,0))
            self.assertEqual(policy["scheduled_aout"], 1/30)

    def test_reject_different_partner_redshift(self):
        parent = self.parent("l")
        self.partner.write_text(json.dumps(dict(model="q", step=789, aexp=.026)))
        with self.assertRaises(AssertionError):
            prepare("l", parent, self.partner, 5, 1/30)
        self.assertFalse(Path("effective.nml").exists())


if __name__ == "__main__":
    unittest.main()
