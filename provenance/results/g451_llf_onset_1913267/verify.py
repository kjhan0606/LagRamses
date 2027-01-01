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

    def test_cooling_after_refinement(self):
        grid = "".join(f" Level {i:2} has {8**(i-1)} grids\n" for i in range(1,9))
        grid += "".join(f" Level {i} has 27 grids\n" for i in range(9,14))
        def row(level, n):
            return (f"[RAR_COOLING_LEVEL] level={level} step=840 aexp= 0.0213 "
                    f"leaf_updates={n} nonfinite_cells=0\n")
        # One oct at the next finer level replaces one leaf.
        base = 8**8-27
        total = base+4*189+216
        fine = row(13,216)
        block = grid+fine+"".join(row(l,189) for l in range(12,8,-1))+row(8,base)
        def read(s):
            return audit.cooling_record_count(s,840,.0213,total)
        self.assertEqual(read(block),6)
        for bad in [block.replace(fine,""), block.replace(fine,fine+fine),
                    block.replace(" Level 13 has 27 grids\n",""),
                    block.replace(fine,row(13,215)).replace(row(12,189),row(12,190)),
                    block.replace("step=840","step=839",1)]:
            with self.assertRaises(AssertionError):
                read(bad)

    def test_refined_prefix(self):
        root=Path("/gpfs/kjhan/RAR_QUMOND/runs")
        saved=json.loads((audit.HERE/"refinement_step847.json").read_text())
        self.assertEqual(audit.audit(root,saved["prefixes"]),saved)
        self.assertEqual(saved["cooling_level_records"],68*5+8*6)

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
