"""Check the paired runner's input contract using dummy table bytes."""
from pathlib import Path
from unittest.mock import patch
import shutil
import tempfile
import unittest
import numpy as np

import prepare_qumond_cosmo_stellar as prep
from check_grafic_zoom_reader import read_header, INT
from check_qumond_cosmo_step import write_inputs


class Staging(unittest.TestCase):
    def archive(self, root):
        directory = root/"archive"
        directory.mkdir()
        shutil.copyfile(prep.ARCHIVE/"effective.nml",directory/"effective.nml")
        for name in prep.TABLES:
            (directory/name).write_text("dummy "+name)
        entries = [f"{prep.digest(directory/n)}  {n}" for n in (*prep.TABLES,"effective.nml")]
        (directory/"inputs.sha256").write_text("\n".join(entries))
        return directory

    def test_verified_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = self.archive(root)
            with patch.object(prep,"ARCHIVE",archive):
                prep.stage(root,archive)
                with self.assertRaises(FileExistsError):
                    prep.stage(root,archive)
            n,q = [(root/model/"effective.nml").read_text() for model in ("newtonian","qumond")]
            self.assertEqual(n.replace("use_mond=.false.","use_mond=.true."),q)
            for setting in ("feedback_mode='channel_resolved'","eps_star=0.3","t_star=0.",
                            "noutput=1","aout=1.1","tout=1.0d100","foutput=1000000000",
                            "fbackup=1000000000","sf_birth_properties=.false.","metal=.true.",
                            "m_star=0.1","ic_refmap_fixed=.true.","nstepmax=4","pic=.true."):
                self.assertEqual(q.count(setting),1,setting)
            for lev in (3,4,5):
                size = 2**lev
                folder = root/f"ic{lev}"
                with (folder/"ic_deltab").open("rb") as stream:
                    expected = read_header(stream)
                fields = {}
                for name in ("tempb","pvar_00001","pvar_00002","pvar_00003","pvar_00006"):
                    with (folder/("ic_"+name)).open("rb") as stream:
                        self.assertEqual(read_header(stream),expected)
                        planes = []
                        for _ in range(size):
                            length, = INT.unpack(stream.read(4))
                            self.assertEqual(length,4*size**2)
                            planes.append(np.frombuffer(stream.read(length),dtype="<f4"))
                            self.assertEqual(INT.unpack(stream.read(4)),(length,))
                        self.assertEqual(stream.read(),b"")
                        fields[name] = np.asarray(planes,dtype=float)
                np.testing.assert_array_equal(fields["tempb"],127.)
                z = fields["pvar_00001"]
                np.testing.assert_array_equal(z,1/512)
                np.testing.assert_array_equal(z,fields["pvar_00006"])
                np.testing.assert_array_equal(z+fields["pvar_00002"]+fields["pvar_00003"],1.)

    def test_tampered_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = self.archive(root)
            (archive/"history.nml").write_text("changed")
            with patch.object(prep,"ARCHIVE",archive), self.assertRaisesRegex(ValueError,"history"):
                prep.stage(root,archive)
            self.assertFalse((root/"qumond").exists())

    def test_gas_path_unchanged(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_inputs(root,cooling=True,empty_pic=True)
            self.assertFalse(list(root.glob("ic*/ic_pvar_*")))
            self.assertIn("metal=.false.",(root/"qumond_pic/effective.nml").read_text())
