"""Exercise the restart staging code without a RAMSES job or GPFS inputs."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from g451_l13_history import link_restart_inputs


class RestartDirectories(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name).resolve()
        self.parent = self.root / "first"
        self.parent.mkdir()
        self.names = ["ssp", *(f"ic{i}" for i in range(8, 14))]
        for name in self.names:
            source = self.root / name
            source.mkdir()
            (self.parent/name).symlink_to(Path("..")/name)
        (self.root / "ssp/history.nml").write_text("synthetic")

    def test_repeated_segments(self):
        parent = self.parent
        for i in range(64):
            dest = self.root / f"part_{i}"
            dest.mkdir()
            linked = link_restart_inputs(parent, dest, 13)
            self.assertEqual(set(linked), set(self.names))
            for name in self.names:
                self.assertEqual((dest/name).readlink(), self.root/name)
                self.assertTrue((dest/name).samefile(self.parent/name))
            parent = dest
        self.assertEqual((parent/"ssp/history.nml").read_text(), "synthetic")

    def test_l12_and_preexisting_broken_link(self):
        dest = self.root / "l12"
        dest.mkdir()
        targets = link_restart_inputs(self.parent, dest, 12)
        self.assertNotIn("ic13", targets)
        self.assertEqual(len(targets), 6)
        nxt = self.root/"next"
        nxt.mkdir()
        (nxt/"ssp").symlink_to("absent")
        with self.assertRaises(FileExistsError):
            link_restart_inputs(dest, nxt, 12)
        self.assertEqual((nxt/"ssp").readlink(), Path("absent"))
        self.assertFalse((nxt/"ic8").is_symlink())

    def test_incomplete_parent(self):
        dest = self.root / "next"
        dest.mkdir()
        (self.parent/"ssp").unlink()
        with self.assertRaises(FileNotFoundError):
            link_restart_inputs(self.parent, dest, 13)
        self.assertEqual(list(dest.iterdir()), [])
        (self.parent/"ssp").write_text("regular file")
        with self.assertRaises(ValueError):
            link_restart_inputs(self.parent, dest, 13)
        self.assertEqual(list(dest.iterdir()), [])

    def test_batch_invocation(self):
        here = Path(__file__).resolve().parent
        script = (here/"g451_l13_restart.sbatch").read_text()
        stanza = script.split('>restart_directories.json <<\'PY\'\n', 1)[1].split("\nPY\n", 1)[0]
        dest = self.root / "run"
        dest.mkdir()
        (dest / "g451_l13_history.py").write_bytes((here/"g451_l13_history.py").read_bytes())
        import sys
        record = subprocess.check_output([sys.executable, "-sB", "-", str(self.parent), "13"],
                                         cwd=dest, text=True, input=stanza)
        self.assertEqual(json.loads(record), {name: str(self.root/name) for name in self.names})
        self.assertIn("policy.json restart_directories.json ramses_final3d", script)


if __name__ == "__main__":
    unittest.main()
