"""Check the import environment of the isolated G451 Slurm analysis."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest


class RARStaging(unittest.TestCase):
    def test_standalone_imports(self):
        tools = Path(__file__).resolve().parent
        script = (tools / "g451_rar_epoch.sbatch").read_text()
        batch = script.replace("\\\n", " ")
        modules = re.search(r"^for f in (g451_rar_epoch [^;]+);\s*do", batch, re.M)[1].split()
        tests = re.search(r"-m unittest -v ([^>]+)>tests.txt", batch)[1].split()
        with tempfile.TemporaryDirectory() as tmp:
            for module in modules:
                shutil.copyfile(tools / (module + ".py"), Path(tmp) / (module + ".py"))
            # Neither a full git checkout nor site paths should mask a missing module.
            env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
            env.update(MPLCONFIGDIR=tmp, MPLBACKEND="Agg", OPENBLAS_NUM_THREADS="1")
            names = ["g451_rar_epoch", "g451_sky_rotation", *tests]
            code = ("import importlib, pathlib, sys\n"
                    "for name in sys.argv[1:]:\n"
                    "    path = pathlib.Path(importlib.import_module(name).__file__)\n"
                    "    if path.resolve().parent != pathlib.Path.cwd(): raise ImportError(path)")
            subprocess.run([sys.executable, "-sB", "-c", code, *names],
                           cwd=tmp, env=env, check=True)


if __name__ == "__main__":
    unittest.main()
