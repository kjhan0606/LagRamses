from pathlib import Path
import gzip
import struct
import tempfile
import unittest

from lcdm_g434_metal_layout import FIELDS, LEVELS, stage, verify, primordial_files, scalar_layout, preflight


class MetalLayoutTest(unittest.TestCase):
    archive = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"

    def test_fixed_reader_slots(self):
        control = (self.archive/"effective.nml").read_text()
        self.assertEqual(scalar_layout(control)["mask_slot"],6)
        with self.assertRaisesRegex(ValueError,"Primordial"):
            scalar_layout(control,primordial=True)
        metal = control.replace("metal=.false.","metal=.true.")
        plan = scalar_layout(metal,primordial=True)
        self.assertEqual(plan["primordial_slots"],[7,8])
        self.assertEqual(plan["reserved_elements"],list(range(7,18)))
        self.assertEqual(plan["mask_slot"],18)
        for extra in ("sf_virial","delayed_cooling"):
            with self.assertRaisesRegex(ValueError,"overlaps"):
                scalar_layout(metal.replace("&PHYSICS_PARAMS","&PHYSICS_PARAMS\n"+extra+"=.true."))
        for change in ("sink=.true.","eps_star=0.01","ivar_refine=18","use_sgs=.true."):
            key = change.split("=")[0]
            lines = [change if row.strip().startswith(key+"=") else row for row in metal.splitlines()]
            with self.assertRaises(ValueError):
                scalar_layout("\n".join(lines))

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
            (root/"effective.nml").write_text((self.archive/"effective.nml").read_text().replace(
                "metal=.false.","metal=.true."))
            self.assertEqual(preflight(root)["mask_slot"],18)
            with self.assertRaisesRegex(ValueError,"passive files"):
                preflight(root,primordial=True)
            for level in LEVELS:
                for slot in (2,3):
                    (root/f"ic{level}/ic_pvar_{slot:05d}").touch()
            self.assertEqual(preflight(root,primordial=True)["primordial_slots"],[7,8])
            (root/"ic12/ic_pvar_00013").unlink()
            (root/"ic12/ic_pvar_00013").symlink_to(root/"ic12/ic_pvar_00002")
            with self.assertRaisesRegex(ValueError,"mask source"):
                preflight(root,primordial=True)
            with self.assertRaises(FileExistsError):
                stage(root,source)

    def test_archived_control_and_relocated_mask(self):
        archive = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"
        with gzip.open(archive/"run.log.gz","rt") as stream:
            log = stream.read()
        verify(log,metal=False)
        with self.assertRaises(ValueError):
            verify(log)
        lines = [line.strip() for line in log.splitlines() if "ic_pvar_" in line]
        self.assertEqual(len(lines),195)
        for bad in (lines[13:],lines+lines[-13:],lines[:1]+lines[2:],lines[::-1]):
            with self.assertRaises(ValueError):
                verify("nvar=18) ichem=6\n"+"\n".join(bad),metal=False)
        for primordial in (False,True):
            reads = {2,3,13} if primordial else {13}
            events = ["nvar=18) imetal=6 ichem=7"]
            for line in lines:
                path = next(word for word in line.split() if "ic_pvar_" in word)
                events.append("Reading file "+path if int(path[-5:]) in reads
                              else "File "+path+" not found")
            relocated = "\n".join(events)
            verify(relocated,primordial)
            for bad in (relocated.replace("ichem=7","ichem=8"),
                        relocated.replace("00013","00001",1),
                        relocated.replace("00002","00003",1),
                        "\n".join(events[:-13]),relocated+"\n imetal=8"):
                with self.assertRaises(ValueError):
                    verify(bad,primordial)
            with self.assertRaises(ValueError):
                verify(relocated,not primordial)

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
