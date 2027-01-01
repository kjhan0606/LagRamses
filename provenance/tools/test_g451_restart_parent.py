"""Exercise the direct and recovered restart checks in the batch script."""
from pathlib import Path
import hashlib
import subprocess
from tempfile import TemporaryDirectory
import unittest

SCRIPT = Path(__file__).with_name("g451_pair_update.sbatch").read_text()
CHECK = SCRIPT[SCRIPT.index("verify_restart_parent(){"):SCRIPT.index("stage_live_pair(){")]


def seal(path, *names):
    path.write_text("".join(f"{hashlib.sha256((path.parent/n).read_bytes()).hexdigest()}  {n}\n"
                            for n in names))


class TestParent(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        parent = self.parent = Path(tmp.name)/"parent"
        child = self.child = Path(tmp.name)/"child"
        for d in (parent, child):
            (d/"output_00004").mkdir(parents=True)
        self.data = parent/"output_00004/data_00004.h5"
        self.data.write_text("synthetic")
        self.link = child/"output_00004/data_00004.h5"
        self.link.symlink_to(self.data)
        self.sources = [parent/"checkpoint.sha256", parent/"artifacts.sha256"]
        for file in self.sources:
            file.write_text(file.name)
        seal(child/"parents.sha256", *self.sources)
        seal(child/"inputs.sha256", "parents.sha256")
        seal(child/"artifacts.sha256", "inputs.sha256", "parents.sha256")

    def check(self, branch="q", epoch="z39"):
        result = subprocess.run(["bash", "-euc", CHECK+'\nverify_restart_parent "$@"',
                                 "test", self.child, self.parent, branch, epoch], capture_output=True)
        return result.returncode == 0

    def test_sealed_list(self):
        self.assertTrue(self.check())
        self.assertFalse(self.check("l"))
        self.assertFalse(self.check("q","z29"))
        self.link.unlink()
        self.link.write_text("unrelated")
        self.assertFalse(self.check())

    def test_changed_list(self):
        with (self.child/"parents.sha256").open("a") as f:
            f.write("\n")
        self.assertFalse(self.check())

    def test_changed_parent(self):
        self.sources[1].write_text("changed")
        self.assertFalse(self.check())

    def test_direct(self):
        (self.child/"parents.sha256").unlink()
        seal(self.child/"inputs.sha256", *self.sources)
        seal(self.child/"artifacts.sha256", "inputs.sha256")
        self.assertTrue(self.check("l"))
        self.assertTrue(self.check("q","z29"))
        self.sources[0].write_text("changed")
        self.assertFalse(self.check("l"))
