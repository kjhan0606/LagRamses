import gzip
import tempfile
from pathlib import Path
import unittest

from lcdm_g434_adaptive_start import ARCHIVE, CUT, DM, census, decks, prepare, compare_start


class AdaptiveStart(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with gzip.open(ARCHIVE/"run.log.gz","rt") as f:
            cls.log = f.read()

    def test_no_extra_seed_level(self):
        pair = decks()
        for text in pair.values():
            for item in ("nstepmax=0","noutput=1","aout=1.1","tout=1.0d100",
                         "foutput=1000000000","fbackup=1000000000","levelmax=13",
                         "sink=.false.","metal=.true.","cooling=.false.","eps_star=0.0"):
                self.assertIn(item,text)
            self.assertEqual(text.count("initfile("),5)
            self.assertIn("initfile(5)='ic12'",text)
        self.assertEqual(pair["fixed"].split("&REFINE_PARAMS")[0],
                         pair["adaptive"].split("&REFINE_PARAMS")[0])
        self.assertIn("ivar_refine=18",pair["adaptive"])
        self.assertTrue(DM/8**12<CUT<DM/8**11)

    def test_no_legacy_yields(self):
        from lcdm_g434_adaptive_start import check_stage, NO_TABLE
        for mode,text in decks().items():
            self.assertEqual(text.count(f"yieldtablefilename='{NO_TABLE}'"),1)
            with tempfile.TemporaryDirectory() as tmp:
                (Path(tmp)/NO_TABLE).touch()
                with self.assertRaisesRegex(ValueError,"legacy yield"):
                    check_stage(Path(tmp),mode,None)

    def test_archived_counts(self):
        report = census(self.log)
        self.assertEqual(report["total_particles"],75559226)
        self.assertEqual(report["particles_by_ic_level"][12],56748992)
        self.assertAlmostEqual(sum(n*report["expected_particle_mass_code"][l]
                                   for l,n in report["particles_by_ic_level"].items()),DM)
        # An adiabatic slot-6 reader is not proof of either slot-18 run.
        with self.assertRaises(ValueError):
            compare_start(self.log,self.log)

    def test_unexpected_leaf_or_particle(self):
        for old,new in (("Starting time integration","Level 13 has 1 grids\n Starting time integration"),
                        ("7093624 grids","7093623 grids"),("9329701 /","9329702 /")):
            with self.assertRaises(ValueError):
                census(self.log.replace(old,new,1))

    def test_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"adaptive").mkdir()
            with self.assertRaises(FileExistsError):
                prepare(root,root)
            self.assertFalse((root/"fixed").exists())

    def test_synthetic_modes(self):
        events = []
        for line in self.log.splitlines():
            if "ic_pvar_" in line:
                path = next(x for x in line.split() if "ic_pvar_" in x)
                line = ("Reading file "+path if int(path[-5:]) in (2,3,13)
                        else "File "+path+" not found")
            if "ichem   =" in line:
                line = "imetal=6 ichem=7"
            events.append(line)
        fixed = "\n".join(events)
        adaptive = "\n".join(line for line in events if "IC refinement map fixed:" not in line
                              and "source=ic_refmap" not in line)
        with self.assertRaisesRegex(ValueError,"density map"):
            compare_start(fixed,adaptive)
        out = compare_start(fixed,adaptive+"\n[RAR_AMR_MAP] source=density level=8 step=0")
        self.assertEqual(out["fixed"],out["adaptive"])
