from pathlib import Path
import subprocess
import tempfile
import unittest

from lcdm_g434_build_parity import BASE
from lcdm_g434_jeans_pair import COOL, compare, verify_sources

TOOLS = Path(__file__).resolve().parent
REV = "9caad93707e30ecb12ce3e29449a0a46832f3b20"


class Pair(unittest.TestCase):
    def test_patch_scope(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = subprocess.check_output(["git","show",REV+":"+COOL],cwd=TOOLS)
            (root/"original.f90").write_bytes(raw)
            for patch, name in (("ledger","legacy"),("proper","proper")):
                file = root/name/"source"/COOL
                file.parent.mkdir(parents=True)
                file.write_bytes(raw)
                p = root/(patch+".patch")
                p.write_bytes((TOOLS/f"g434_jeans_{patch}.patch").read_bytes())
                subprocess.run(["git","apply",str(p)],cwd=root/name/"source",check=True)
                raw = file.read_bytes()
            hashes = verify_sources(root)
            self.assertNotEqual(hashes["legacy"],hashes["proper"])
            thermal = root/"thermal/source"/COOL
            thermal.parent.mkdir(parents=True)
            thermal.write_bytes(raw)
            patch = root/"thermal.patch"
            patch.write_bytes((TOOLS/"g434_jeans_thermal.patch").read_bytes())
            subprocess.run(["git","apply",str(patch)],cwd=root/"thermal/source",check=True)
            new = verify_sources(root)
            self.assertEqual(new["proper"],hashes["proper"])
            self.assertNotEqual(new["thermal"],new["proper"])
            file.write_bytes(raw+b"! unrelated edit\n")
            with self.assertRaises(ValueError):
                verify_sources(root)

    @unittest.skipUnless((BASE/"make.log").exists(),"Group 434 archive required")
    def test_identical_wrong_flags(self):
        log = (BASE/"make.log").read_text()
        self.assertEqual(compare([log,log])["linked"],173)
        bad = log.replace("-DNVAR=18","-DNVAR=17")
        with self.assertRaises(ValueError):
            compare([bad,bad])
