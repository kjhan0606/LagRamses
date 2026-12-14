import json
from pathlib import Path
import struct
import tempfile
import unittest

from lcdm_g434_headers import check, LEVELS, FIELDS


class Headers(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root = self.root = Path(folder.name)
        ref = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560"
        (root/"effective.nml").write_bytes((ref/"reader_1746923/effective.nml").read_bytes())
        geometry = dict(candidate_group=434,initial_redshift=99,levels={})
        for level in LEVELS:
            n = 256 if level==8 else 8
            geometry["levels"][level] = dict(shape_xyz=[n]*3)
            d = root/f"ic{level}"
            d.mkdir()
            template = d/"ic_deltab"
            dx = 25/.6736/2**level
            with template.open("wb") as f:
                f.write(struct.pack("<4i9fi",48,n,n,n,dx,0.,0.,0.,.01,.315,.685,67.36,.0493017,48))
                f.truncate(56+n*(8+4*n*n))
            for field in set(FIELDS)-{"deltab"}:
                (d/("ic_"+field)).hardlink_to(template)
        (root/"geometry_z99.json").write_text(json.dumps(geometry))

    def test_layouts_and_registration(self):
        self.assertEqual(check(self.root)["levels"][12]["fields"],12)
        for level in LEVELS:
            d = self.root/f"ic{level}"
            (d/"ic_pvar_00001").rename(d/"ic_pvar_00013")
        check(self.root,metal=True)
        with self.assertRaisesRegex(ValueError,"passive"):
            check(self.root)
        for level in LEVELS:
            d = self.root/f"ic{level}"
            for slot in (2,3):
                (d/f"ic_pvar_{slot:05d}").hardlink_to(d/"ic_refmap")
        self.assertEqual(check(self.root,metal=True,primordial=True)["levels"][10]["fields"],14)

        for level in LEVELS:
            d = self.root/f"ic{level}"
            for slot in (1,6):
                (d/f"ic_pvar_{slot:05d}").hardlink_to(d/"ic_refmap")
        self.assertEqual(check(self.root,metal=True,lowz=True)["levels"][12]["fields"],16)
        with self.assertRaises(ValueError):
            check(self.root,metal=True,lowz=True,primordial=True)
        (self.root/"ic12/ic_pvar_00006").unlink()
        with self.assertRaisesRegex(ValueError,"passive"):
            check(self.root,metal=True,lowz=True)

    def test_invalid_geometry(self):
        for offset,value,message in [(48,.04,"cosmology"),(32,.02,"redshift"),(16,.5,"size"),
                                     (20,25/.6736/4096,"registered"),(20,25/.6736/4096*16,"outside")]:
            with self.subTest(offset=offset), (self.root/"ic12/ic_deltab").open("r+b") as f:
                f.seek(offset)
                original = f.read(4)
                f.seek(offset)
                f.write(struct.pack("<f",value))
                f.flush()
                with self.assertRaisesRegex(ValueError,message):
                    check(self.root)
                f.seek(offset)
                f.write(original)

    def test_inconsistent_velocity(self):
        p = self.root/"ic11/ic_velbz"
        p.unlink()
        p.write_bytes((self.root/"ic12/ic_velbz").read_bytes())
        with self.assertRaisesRegex(ValueError,"Inconsistent"):
            check(self.root)
