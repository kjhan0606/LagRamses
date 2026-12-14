from pathlib import Path
import tempfile
import unittest

from lcdm_g434_metal_layout import FIELDS, LEVELS, stage, verify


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
