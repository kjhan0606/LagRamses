import gzip
import hashlib
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

from lcdm_g434_lowz import ARCHIVE, LEVELS, check, fractions, prepare, storage, verify
from lcdm_g434_metal_layout import FIELDS


class LowZTest(unittest.TestCase):
    def test_closure(self):
        self.assertEqual(storage(),2726988960)
        self.assertEqual(fractions()[1],2.**-26)
        for z in (2.**-27,2.**-30,0.,.04):
            with self.assertRaises(ValueError):
                fractions(z)

    def test_staging(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reader = root/"reader_1746923"
            reader.mkdir()
            source = root/"source"
            header = struct.pack("<4i9fi",48,2,3,4,*range(9),48)
            template = header+struct.pack("<i6fi",24,*range(6),24)*4
            rows = []
            for level in LEVELS:
                dest = source/f"ics/level_{level:03d}"
                dest.mkdir(parents=True)
                for field in FIELDS:
                    path = dest/("ic_"+field)
                    path.write_bytes(template)
                    rows.append(f"{hashlib.sha256(template).hexdigest()}  {path.relative_to(source)}\n")
            for dest in (reader,root):
                (dest/"selected_inputs.sha256").write_text("".join(rows))
            text = (ARCHIVE/"reader_1746923/effective.nml").read_text()
            (root/"effective.nml").write_text(text.replace("metal=.false.","metal=.true."))
            with patch("lcdm_g434_lowz.ARCHIVE",root),patch("lcdm_g434_lowz.storage",return_value=20*len(template)):
                prepare(root,source)
                with self.assertRaises(FileExistsError):
                    prepare(root,source)
            for level in LEVELS:
                folder = root/f"ic{level}"
                z,h,he,o = [struct.unpack_from("<f",(folder/f"ic_pvar_{i:05d}").read_bytes(),60)[0]
                            for i in (1,2,3,6)]
                self.assertEqual(z,o)
                self.assertEqual(h+he+z,1.)
                self.assertEqual((folder/"ic_pvar_00013").read_bytes(),template)
            (root/"ic9/ic_pvar_00006").write_bytes(template)
            with self.assertRaisesRegex(ValueError,"composition"):
                check(root)

    def test_reader_log(self):
        with gzip.open(ARCHIVE/"reader_1746923/run.log.gz","rt") as stream:
            lines = [line for line in stream if "ic_pvar_" in line]
        expected = ["nvar=18) imetal=6 ichem=7"]
        for line in lines:
            path = next(word for word in line.split() if "ic_pvar_" in word)
            expected.append("Reading file "+path if int(path[-5:]) in {1,2,3,6,13}
                            else "File "+path+" not found")
        log = "\n".join(expected)
        verify(log,enriched=True)
        with self.assertRaises(ValueError):
            verify(log.replace("Reading file ic8/ic_pvar_00006","File ic8/ic_pvar_00006 not found",1),enriched=True)
