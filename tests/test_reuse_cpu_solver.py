"""Exercise full build reuse with dummy bytes. No build or solver launch."""
import hashlib
from pathlib import Path
import subprocess
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]


class BinaryContract(unittest.TestCase):
    def test_verified_copy_and_rejections(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            donor = root/"builds/bimond_rational_7"
            donor.mkdir(parents=True)
            (donor/"source").symlink_to(REPO)
            (root/"source/bin").mkdir(parents=True)
            head = subprocess.check_output(["git","-C",REPO,"rev-parse","HEAD"], text=True).strip()
            (donor/"revision.txt").write_text("commit "+head+"\n")
            (donor/"COMPLETE").write_text("BUILD_COMPLETE\n")
            dummy = donor/"ramses_final3d"
            dummy.write_bytes(b"fake executable")
            dummy.chmod(0o700)
            digest = hashlib.sha256(dummy.read_bytes()).hexdigest()
            (donor/"payload.sha256").write_text(digest+"  ramses_final3d\n")
            for d in (root,donor):
                for name in ("compiler.txt","modules.txt"):
                    (d/name).write_text(name)
            script = """
set -Eeuo pipefail
repo=$1
revision=$2
root=$PWD
base=$PWD
source "$repo/provenance/tools/rar_uniform_cpu_build.sh"
if [[ ! -f builds/bimond_rational_7/build_options.txt ]]; then
    cp build_options.txt builds/bimond_rational_7/
fi
reuse_full_cpu_solver 7 "$3"
"""
            def attempt(expected=digest, revision=head):
                return subprocess.run(["bash","-c",script,"test",REPO,revision,expected],
                                      cwd=root, capture_output=True, text=True)
            result = attempt()
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual((root/"executable_revision.txt").read_text().strip(),head)
            exe = root/"source/bin/ramses_final3d"
            self.assertEqual(exe.read_bytes(),dummy.read_bytes())
            self.assertNotEqual(attempt().returncode,0)
            exe.unlink()
            self.assertNotEqual(attempt("0"*64).returncode,0)
            exe.unlink()
            self.assertNotEqual(attempt(revision="0"*40).returncode,0)
            (donor/"compiler.txt").write_text("different")
            self.assertNotEqual(attempt().returncode,0)
            (donor/"compiler.txt").write_text("compiler.txt")
            dummy.write_bytes(b"tampered")
            self.assertNotEqual(attempt().returncode,0)
            self.assertFalse(exe.exists())
