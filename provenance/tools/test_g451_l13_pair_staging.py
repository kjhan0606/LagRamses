"""Run the G451 pair tests with only the modules copied by its batch job."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


class L13PairStaging(unittest.TestCase):
    def test_staged_pair_tests(self):
        tools = Path(__file__).resolve().parent
        script = (tools / "g451_l13_pair.sbatch").read_text().replace("\\\n", " ")
        declaration = re.search(r"^for name in (g451_l13_pair [^;]+); do", script, re.M)
        self.assertIsNotNone(declaration)
        with TemporaryDirectory() as stage:
            for name in declaration[1].split():
                source = tools / (name + ".py")
                shutil.copyfile(source, Path(stage) / source.name)
            env = {key: value for key, value in os.environ.items()
                   if key not in {"PYTHONPATH", "PYTHONHOME", "PYTHONOPTIMIZE", "LD_LIBRARY_PATH"}}
            env.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
                       MPLCONFIGDIR=stage, MPLBACKEND="Agg")
            # Exercise the batch script's actual path lookup. The Hilbert table
            # lives under patch/ at the repository root, outside provenance/.
            repo = tools.parents[1]
            command, = [line for line in script.splitlines() if line.endswith(">hilbert.f90")]
            helper, = [line for line in script.splitlines() if line.startswith("show(){")]
            subprocess.run(["bash", "-ec", helper + "\n" + command], cwd=stage,
                           env=dict(env, repo=str(repo), rev="HEAD"), check=True)
            subprocess.run([sys.executable, "-sB", "-c", "import g451_repack, g451_hilbert"],
                           cwd=stage, env=env, check=True)
            subprocess.run([sys.executable, "-sB", "test_g451_l13_pair.py"],
                           cwd=stage, env=env, check=True)


if __name__ == "__main__":
    unittest.main()
