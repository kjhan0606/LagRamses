"""Synthetic stellar activation messages over the archived thermal startup."""
import gzip
import hashlib
import re
import tempfile
import unittest
import os
from pathlib import Path

from lcdm_g434_stellar_start import audit, control, deck, inventories


class StellarStartup(unittest.TestCase):
    def test_runner_contract(self):
        script=Path(__file__).with_name("lcdm_g434_stellar_start.sbatch").read_text()
        self.assertIn(hashlib.sha256(deck().encode()).hexdigest()+"  effective.nml",script)
        self.assertIn("rar_birth_level=12",deck())
        self.assertIn("feedback_mode='channel_resolved'",deck())

    def test_null_replay(self):
        old=gzip.decompress((control/"run.log.gz").read_bytes()).decode()
        mock=re.sub(r"File (ic\d+/ic_pvar_00001) not found",r"Reading file \1",old)
        mock+="\nRAR_BIRTH_MASK slot=18 min_level=12 cut=0.5\n"
        for row in inventories(mock):
            self.assertGreater(row[8],0)
        def zero(m):
            return m[1]+"0.0"
        mock,n=re.subn(r"(RAR_GLOBAL_INVENTORY_V1\s*(?:before|after)_cooling\s+(?:\S+\s+){8})\S+",zero,mock)
        self.assertEqual(n,2)
        with tempfile.TemporaryDirectory() as temp:
            self.addCleanup(os.chdir,Path.cwd())
            os.chdir(temp)
            log=Path("run.log")
            log.write_text(mock)
            audit()
            for bad in (old, mock.replace("min_level=12","min_level=11"),
                        mock.replace("Reading file ic8/ic_pvar_00001","File ic8/ic_pvar_00001 not found",1),
                        mock+"\nRAR_STELLAR_BIRTH_V1",mock+"\nFine multigrid Poisson failed to converge"):
                log.write_text(bad)
                with self.assertRaises(ValueError):
                    audit()
