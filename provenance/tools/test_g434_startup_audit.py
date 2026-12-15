import json
import gzip
from pathlib import Path
import tempfile
import unittest
from lcdm_g434_startup_audit import audit, step
from lcdm_g434_adaptive_start import ARCHIVE


class Startup(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with gzip.open(ARCHIVE/"run.log.gz","rt") as f:
            cls.log = f.read()

    def test_solver(self):
        out = step(self.log)
        self.assertEqual(out["l13_grids"],0)
        self.assertEqual(out["final_grids"][12],8442119)
        self.assertEqual(step(self.log+"\n Level 13 has 17 grids")["l13_grids"],17)
        for bad in (self.log+"\n Level 13 has 999999999 grids",
                    self.log+"WARN: Fine multigrid Poisson failed to converge",
                    self.log.replace("uold=         0","uold=         1",1),
                    self.log.replace("FFT direct solve DONE","missing"),
                    self.log.replace("eint= 4.42E-12","eint=-1.0")):
            with self.assertRaises(ValueError):
                step(bad)

    def test_two_mock_layouts(self):
        with tempfile.TemporaryDirectory() as tmp:
            for mode in ("fixed","adaptive"):
                folder = Path(tmp)/mode
                folder.mkdir()
                (folder/"geometry_z99.json").write_bytes(
                    (ARCHIVE.parent/"measured/geometry_z99.json").read_bytes())
                lines = []
                for line in self.log.splitlines():
                    if "ic_pvar_" in line:
                        name = next(x for x in line.split() if "ic_pvar_" in x)
                        line = ("Reading file "+name if int(name[-5:]) in (2,3,13)
                                else "File "+name+" not found")
                    if "ichem   =" in line:
                        line = "imetal=6 ichem=7"
                    if mode=="adaptive":
                        if "IC refinement map fixed:" in line:
                            continue
                        line = line.replace("source=ic_refmap_preserved","source=density")
                    lines.append(line)
                from lcdm_g434_adaptive_start import census
                for rank,n in census(self.log)["particles_by_rank"].items():
                    for stage in ("loaded","exchanged"):
                        lines.append(f"RAR_G434_PHASE_V1 {stage} {rank} {n} 0 12 34")
                (folder/"run.log").write_text("\n".join(lines))
                report = audit(folder)
                (folder/"audit.json").write_text(json.dumps(report))
                self.assertEqual(report["initial"]["total_particles"],75559226)
                (folder/"backup_00001").mkdir()
                with self.assertRaisesRegex(ValueError,"dump"):
                    audit(folder)
