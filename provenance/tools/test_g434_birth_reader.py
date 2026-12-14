import gzip
import json
from pathlib import Path
import tempfile
import unittest

from lcdm_g434_birth_reader import compare


class ReaderPair(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        archive = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"
        reference = (archive/"run.log.gz").read_bytes()
        (self.root/"reference_1746923.log.gz").write_bytes(reference)
        self.log = gzip.decompress(reference).decode()
        (self.root/"run.log").write_text(self.log)
        for name in ("reference_density.json","reader_density_check.json"):
            (self.root/name).write_bytes((archive/"reader_density_check.json").read_bytes())

    def test_archived_pair(self):
        report = compare(self.root)
        self.assertTrue(report["matches_printed_diagnostics"])
        self.assertEqual(len(report["current"]["particles_by_rank"]),8)
        json.dumps(report,allow_nan=False)

    def test_reject_mixed_particle_fields_and_new_sources(self):
        for log in (self.log.replace("ic12/ic_velbx","ic12/ic_velcx",1),
                    self.log.replace("ic9/ic_poscx","ic9/ic_poscy",1),
                    self.log.replace("9329701 /","9329700 /",1),
                    self.log+"RAR_BIRTH_MASK"):
            (self.root/"run.log").write_text(log)
            with self.assertRaises(ValueError):
                compare(self.root)

    def test_early_pass_and_map_changes(self):
        (self.root/"run.log").write_text(self.log.replace("active_floored=0","active_floored=1",1)
                                        .replace("flagged=1724","flagged=1725",1))
        self.assertEqual(compare(self.root)["changed"],["density_passes","refinement_history"])

    def test_first_step_change(self):
        (self.root/"run.log").write_text(self.log.replace("eint= 4.42E-12","eint= 4.43E-12"))
        self.assertEqual(compare(self.root)["changed"],["coarse_step_mcons_econs_epot_ekin_eint"])
