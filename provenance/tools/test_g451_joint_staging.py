"""Rehearse the G451 joint observer and its resumed L13 analysis at one Git revision."""
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


REPO = Path(__file__).resolve().parents[2]


class JointStaging(unittest.TestCase):
    def test_joint_and_resumed_pair(self):
        rev = subprocess.check_output(
            ["git", "-C", str(REPO), "rev-parse", "--verify", "--end-of-options",
             os.environ.get("G451_OBSERVER_REV", "HEAD") + "^{commit}"], text=True).strip()

        def source(name):
            return subprocess.check_output(["git", "-C", str(REPO), "show", f"{rev}:{name}"])

        with TemporaryDirectory() as tmp:
            stage = Path(tmp)
            env = dict(os.environ, repo=str(REPO), rev=rev, MPLBACKEND="Agg", MPLCONFIGDIR=tmp,
                       OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
            for key in ("PYTHONPATH", "PYTHONHOME", "PYTHONOPTIMIZE", "LD_LIBRARY_PATH"):
                env.pop(key, None)

            def run(*args):
                subprocess.run(args, cwd=tmp, env=env, check=True)

            def stage_line(script, suffix):
                # Only the file lookups run here. No Slurm commands or output data are needed.
                lines = script.splitlines()
                helper, = [s for s in lines if s.startswith("show(){")]
                command, = [s.strip() for s in lines if s.endswith(">" + suffix)]
                run("bash", "-ec", helper + "\n" + command)
                return (stage / suffix).read_bytes()

            joint = source("provenance/tools/g451_joint_rar.sbatch").decode()
            loops = re.findall(r"^ *for name in ([\w\s]+); do\n *show \"\$name.py\" >\"\$name.py\"",
                               joint.replace("\\\n", " "), re.M)
            self.assertEqual(len(loops), 2)
            for group, check in zip(loops, ["import g451_first_rar_observer",
                                            "import g451_joint_resume, g451_joint_rar, g451_sparc"], strict=True):
                for name in group.split():
                    (stage / f"{name}.py").write_bytes(source(f"provenance/tools/{name}.py"))
                run(sys.executable, "-sB", "-c", check)
            restart = stage_line(joint, "restart.sbatch")
            self.assertEqual(restart, source("provenance/tools/g451_l13_restart.sbatch"))
            self.assertEqual(stage_line(joint, "resolution.sbatch"),
                             source("provenance/tools/g451_ic_resolution.sbatch"))
            pair = stage_line(restart.decode(), "pair.sbatch")
            self.assertEqual(pair, source("provenance/tools/g451_l13_pair.sbatch"))
            self.assertEqual(stage_line(pair.decode(), "hilbert.f90"), source("patch/cuRamses/hilbert.f90"))
            run(sys.executable, "-sB", "-m", "unittest", "test_g451_radial_purity",
                "test_g451_joint_rar", "test_g451_sparc", "test_g451_selection", "test_g451_gas_weights")


if __name__ == "__main__":
    unittest.main()
