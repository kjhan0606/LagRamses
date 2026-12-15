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

    def test_cumulative_bounds(self):
        from lcdm_g434_birth_reader import refinement_bounds
        rows = compare(self.root)["refinement_bounds"]
        self.assertEqual(rows[0]["minimum_new_volume_l12"],0)
        self.assertEqual(rows[0]["minimum_leaves_without_matching_centre"],86543087-75559226)
        self.assertEqual(rows[-1]["minimum_new_volume_l12"],8*(8442119-7093624))
        self.assertEqual(rows[-1]["minimum_leaves_without_matching_centre"],10787960)
        # Refining within L11 changes the leaf count but preserves L11-or-finer volume.
        old = [(8,8**7),(9,1),(10,1),(11,1),(12,1)]
        new = old[:-1]+[(12,2)]
        leaves = {8:8**8-1,9:7,10:7,11:7,12:8}
        middle = refinement_bounds(old,new,leaves)[-2]
        self.assertEqual(middle["minimum_new_volume_l12"],0)
        self.assertEqual(middle["minimum_leaves_without_matching_centre"],7)
        with self.assertRaises(ValueError):
            refinement_bounds(old,old[:-1]+[(12,9)],leaves)
        with self.assertRaises(ValueError):
            refinement_bounds(old,new,dict(leaves,unused=0))

    def test_rank_one_subcycle_record(self):
        from lcdm_g434_birth_reader import fixed_control,rank_one_history
        replay = fixed_control(compare(self.root))
        self.assertEqual(replay["rank_one_changed_steps"],[2,4,6,8])
        self.assertTrue(replay["rank_one_first_visit_matches"])
        self.assertTrue(replay["rank_one_child_counts_close"])
        self.assertEqual(replay["rank_one_l12_difference_vs_reference"],[0]*9)
        visits = replay["rank_one_support"]["reference"]
        self.assertEqual([v["active_l12"] for v in visits[::2]],
                         [6428392,6743144,7065176,7394480,7731088])
        # A changed local owner count must not invalidate global volume.
        (self.root/"run.log").write_text(self.log.replace("active=6743144","active=6743152",1))
        shifted = fixed_control(compare(self.root))
        self.assertFalse(shifted["rank_one_child_counts_close"])
        self.assertEqual(shifted["rank_one_l12_difference_vs_reference"][2],8)
        self.assertEqual(shifted["refinement_bounds"],replay["refinement_bounds"])
        for old,new in (("active=6743144","active=6743143"),("level=11 step=0","level=11 step=1"),
                        ("active=6743144 flagged=0","active=6743144 flagged=1")):
            with self.assertRaises(ValueError):
                rank_one_history(self.log.replace(old,new,1))

    def test_fixed_map_control(self):
        from lcdm_g434_birth_reader import fixed_control
        replay = fixed_control(compare(self.root))
        self.assertFalse(replay["counts_unchanged"])
        self.assertEqual(replay["l12_leaf_change_vs_baseline_end"],0)
        modified = self.log
        for (_,initial),(_,final) in zip(replay["current"]["initial_grids"], replay["current"]["final_grids"]):
            modified = modified.replace(f"has {final:10d} grids",f"has {initial:10d} grids")
        (self.root/"run.log").write_text(modified)
        control = fixed_control(compare(self.root))
        self.assertTrue(control["counts_unchanged"])
        self.assertEqual(control["l12_leaf_change_vs_baseline_end"],-10787960)
        for old,new in (("flagged=1724","flagged=1725"),("active_floored=0","active_floored=1"),
                        ("eint= 4.42E-12","eint= NaN"),("level=11 step=0","level=10 step=0")):
            (self.root/"run.log").write_text(modified.replace(old,new,1))
            with self.assertRaises(ValueError):
                fixed_control(compare(self.root))
