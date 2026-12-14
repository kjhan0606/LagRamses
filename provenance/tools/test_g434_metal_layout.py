from pathlib import Path
import struct
import tempfile
import unittest

from lcdm_g434_metal_layout import FIELDS, LEVELS, stage, verify, primordial_files


class MetalLayoutTest(unittest.TestCase):
    def test_mask_renamed_only_in_new_view(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root/"original"
            manifest = root/"selected_inputs.sha256"
            rows = []
            for level in LEVELS:
                folder = source/f"ics/level_{level:03d}"
                folder.mkdir(parents=True)
                for field in FIELDS:
                    path = folder/("ic_"+field)
                    path.touch()
                    rows.append(f"abc  {path.relative_to(source)}\n")
            manifest.write_text("".join(rows).replace("abc  ics/level_012/ic_pvar","def  ics/level_012/ic_pvar"))
            with self.assertRaisesRegex(ValueError,"copy of the mask"):
                stage(root,source)
            self.assertFalse((root/"ic8").exists())
            manifest.write_text("".join(rows))
            stage(root,source)
            for level in LEVELS:
                folder = root/f"ic{level}"
                self.assertEqual(list(folder.glob("ic_pvar_*")),[folder/"ic_pvar_00013"])
                for field in FIELDS:
                    name = "pvar_00013" if field=="pvar_00001" else field
                    self.assertTrue((folder/("ic_"+name)).samefile(
                        source/f"ics/level_{level:03d}/ic_{field}"))
            with self.assertRaises(FileExistsError):
                stage(root,source)

    def test_log_rejects_wrong_slot_and_partial_reads(self):
        log = "Memory balance (nvar= 18)\n imetal = 6\n ichem = 7\n"
        for level in LEVELS:
            log += f" File ic{level}/ic_pvar_00001 not found\n Reading file ic{level}/ic_pvar_00013\n"
        verify(log)
        for bad in (log.replace("ichem = 7","ichem = 8"),log.replace("00013","00001",1),
                    log+" Reading file ic10/ic_pvar_00013\n"):
            with self.assertRaises(ValueError):
                verify(bad)

    def test_primordial_planes(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            template = folder/"ic_refmap"
            header = struct.pack("<4i9fi",48,2,3,4,*range(9),48)
            original = header+struct.pack("<i6fi",24,*range(6),24)*4
            for bad in (original[:-1],original.replace(header[:4],b"abcd",1)):
                template.write_bytes(bad)
                with self.assertRaises(ValueError):
                    primordial_files(folder)
            template.write_bytes(original)
            primordial_files(folder)
            self.assertEqual(template.read_bytes(),original)
            for slot,fraction in ((2,.76),(3,.24)):
                payload = (folder/f"ic_pvar_{slot:05d}").read_bytes()
                self.assertEqual(payload[:56],header)
                self.assertEqual(len(payload),len(original))
                for plane in struct.iter_unpack("<i6fi",payload[56:]):
                    self.assertEqual(plane[0],24)
                    self.assertEqual(plane[-1],24)
                    for x in plane[1:-1]:
                        self.assertAlmostEqual(x,fraction)
            with self.assertRaises(FileExistsError):
                primordial_files(folder)

    def test_primordial_reads(self):
        log = "nvar=18) imetal=6 ichem=7\n"
        for level in LEVELS:
            base = f"ic{level}/ic_pvar_"
            log += (f"File {base}00001 not found\n" + "".join(
                f"Reading file {base}{n:05d}\n" for n in (2,3,13)))*2
        verify(log,True)
        for bad in (log.replace("00002","00003",1),log.replace("00003","00001",1)):
            with self.assertRaises(ValueError):
                verify(bad,True)
        with self.assertRaises(ValueError):
            verify(log)
