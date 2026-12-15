from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from paired_first_step import log_check,stage,CASES


class FirstStep(TestCase):
    def test_stage(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            parent = root/"paired"
            for model in ("lcdm","qumond"):
                for level in (4,5):
                    (parent/model/f"ic{level}").mkdir(parents=True)
            template = Path(__file__).resolve().parents[2]/"tests/qumond_cosmo_step.nml.in"
            with patch("paired_first_step.reference",return_value=([1.],None,0.)):
                stage(root,parent,template)
                with self.assertRaises(FileExistsError):
                    stage(root,parent,template)
            for branch in CASES:
                run = root/branch/"run"
                text = (run/"effective.nml").read_text()
                self.assertIn(" maxiter_fine=100",text)
                self.assertIn(" nstepmax=1",text)
                self.assertEqual(" pic=.true." in text,branch=="lcdm")
                self.assertEqual(" use_mond=.true." in text,branch=="qumond")
                for lev in (4,5):
                    self.assertEqual((run/f"../ic{lev}").resolve(),
                                     parent/("lcdm" if branch=="lcdm" else "qumond")/f"ic{lev}")

    def test_gravity(self):
        common = ("IC/namelist omega_b consistent\nIC refinement map fixed\n"
                  "FFTW3 CPU direct Poisson solver enabled\nNaN_CHK test: uold= 0 f=0 d0=0\n"
                  "[RAR_IC_DENSITY] level=4 active_floored=0 leaf_floored=0\n"
                  "[RAR_IC_DENSITY] level=5 active_floored=0 leaf_floored=0\nRun completed\n")
        for branch,tag in zip(CASES,("FFT direct solve DONE","RAR_COMPOSITE_MODEL_V1 F 0\n"*2,
                                      "RAR_COMPOSITE_MODEL_V1 T 0\n"*2)):
            log = common+tag
            log_check(log,branch)
            for bad in (common,log+"WARN: Fine multigrid Poisson failed to converge",
                        log.replace("leaf_floored=0","leaf_floored=1"),log.replace("d0=0","d0=1")):
                with self.assertRaises(ValueError):
                    log_check(bad,branch)
            for wrong in set(CASES)-{branch}:
                with self.assertRaises(ValueError):
                    log_check(log,wrong)
