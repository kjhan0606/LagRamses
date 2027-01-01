"""Run this script next to audit.py with the saved prefixes on Grammar."""
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit


class TestRestart(unittest.TestCase):
    def test_mpi_failure(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            for i in range(32):
                (root/f"rank_{i}.log").write_text(f"HDF5 stellar release local count rank={i+1} : 1234\n")
            audit.log_prefix(root)
            with (root/"rank_28.log").open("a") as f:
                f.write(" *** DIAG rank=  29 godunov+sync lev= 8 eint_min= -2.9E-15 neg=     1\n")
            with self.assertRaises(ValueError):
                audit.log_prefix(root)
            (root/"rank_28.log").unlink()
            with self.assertRaises(AssertionError):
                audit.log_prefix(root)

    def test_measure(self):
        root=Path("/gpfs/kjhan/RAR_QUMOND/runs")
        frozen=json.loads((audit.HERE/"audit.json").read_text())
        self.assertEqual(audit.audit(root,frozen["prefixes"]),frozen)
        text,_=audit.log_prefix(root/"g451_z39_l_1913267",frozen["prefixes"])
        state=json.loads((root/"g451_step621_l_1804836/summary.json").read_text())
        def read(s):
            return audit.measure(s,state)
        self.assertEqual(read(text),read(text+"RAR_GLOBAL_INVENTORY_V1after_cooling 783"))
        for old,new in [("nonfinite_cells=0","nonfinite_cells=1"),
                        ("RAR_MERGED_AGN_INVENTORY_V1 before_agn","incomplete"),
                        ("leaf_updates=","leaf_updates=9")]:
            with self.assertRaises(AssertionError):
                read(text.replace(old,new,1))


if __name__=="__main__":
    unittest.main()
