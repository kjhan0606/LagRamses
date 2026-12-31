"""Check that the paired reader inputs cover every GRAFIC level."""
from contextlib import chdir
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from g451_reader_inputs import deck, run
from lcdm_g434_metal_layout import FIELDS
from peak_r2_capacity import hierarchy


FIXTURES = Path.cwd()


def seed_fields(root):
    manifest = []
    rows = [dict(level=level, marked=8) for level in range(8, 14)]
    rows[-1]["fully_refined_trace_cells"] = 1
    root.mkdir()
    (root/"points.txt").write_text(".2 .3 .4\n")
    for model, omega_m in (("l", .315), ("q", .0493017)):
        (root/f"{model}.json").write_text(json.dumps(rows))
        for level in range(8,14):
            folder = root/model/"ics"/f"level_{level:03}"
            folder.mkdir(parents=True)
            dx = 25/.6736/2**level
            header = struct.pack("<i3i9fi",48,2,2,2,dx,0.,0.,0.,.01,omega_m,1-omega_m,67.36,.0493017,48)
            plane = struct.pack("<i4fi",16,1.,1.,1.,1.,16)
            fields = FIELDS if model == "l" else (*FIELDS[:5], "pvar_00001")
            for field in fields:
                path = folder/f"ic_{field}"
                content = header+plane*2
                path.write_bytes(content)
                manifest.append(f"{hashlib.sha256(content).hexdigest()}  {path.relative_to(root)}")
    (root/"fields.sha256").write_text("\n".join(manifest)+"\n")


class ReaderInputs(unittest.TestCase):
    def test_legacy_decks_match_the_verified_g451_inputs(self):
        for model in "lq":
            self.assertEqual(deck(FIXTURES/f"donor_{model}.nml",model),
                             (FIXTURES/f"legacy_{model}.nml").read_text())

    def test_level_13_fields_and_decks(self):
        with TemporaryDirectory() as name, chdir(name):
            seed_fields(Path("seed"))
            for model in "lq":
                shutil.copyfile(FIXTURES/f"donor_{model}.nml",f"donor_{model}.nml")
                Path(model).mkdir()
            with patch("g451_reader_inputs.hierarchy",return_value=dict(octs=42_000_000,cdm=310_000_000)):
                info = run(Path("seed"),"g451","native",13)
            self.assertEqual(info["initial_ic_levels"],[8,13])
            self.assertEqual(info["reader_capacity"]["l"],dict(ngridtot=52_500_000,nparttot=387_500_000))
            self.assertEqual(info["reader_capacity"]["q"],dict(ngridtot=52_500_000,nparttot=4194304))
            self.assertAlmostEqual(info["initial_cdm_mass_msun"],24891.27742045755/8)
            for model in "lq":
                text = Path(model,"effective.nml").read_text()
                self.assertRegex(text,r"""initfile\(6\)=['"]ic13['"]""")
                self.assertNotIn("initfile(7)",text)
                self.assertIn("aout=1.1",text)
                self.assertIn("rar_birth_level=20",text)
                self.assertIn("ngridtot=52500000",text)
            lcdm = Path("l/effective.nml").read_text()
            cut, = re.findall(r"(?m)^\s*mass_cut_refine=(\S+)$",lcdm)
            self.assertEqual(float(cut),2*(1-.0493017/.315)/8**13)
            self.assertIn("npartmax=0",lcdm)
            self.assertIn("m_refine=262144.,32768.,4096.,512.,64.,8*8.",Path("q/effective.nml").read_text())
            self.assertTrue(Path("l/ic13/ic_pvar_00013").samefile("seed/l/ics/level_013/ic_pvar_00001"))
            self.assertTrue(Path("q/ic13/ic_pvar_00014").samefile("seed/q/ics/level_013/ic_refmap"))
            self.assertFalse(Path("q/ic13/ic_poscx").exists())
            tag, = struct.unpack_from("<f",Path("q/ic13/ic_pvar_00013").read_bytes(),60)
            self.assertEqual(tag,13/128)

    def test_hierarchy_counts_the_new_finest_level(self):
        with TemporaryDirectory() as name:
            root = Path(name)
            (root/"l").mkdir()
            marked = {str(i):dict(marked_cells=1) for i in range(8,13)}
            (root/"l/matched.json").write_text(json.dumps(
                dict(marked,**{"13":dict(marked_cells=8)},finest_ic=13,box_mpc_h=25)))

            def mask(_path, _z, level, *, box_mpc_h):
                self.assertEqual(box_mpc_h,25)
                out = np.zeros((32,)*3)
                out[16,16,16] = 1.
                return out,np.full(3,2**(level-1)-16)

            with patch("peak_r2_capacity.grid",side_effect=mask):
                result = hierarchy(root)
            self.assertEqual(result["finest"],13)
            self.assertGreater(result["cdm_by_level"][13],0)
            self.assertEqual(result["raw_marked"],8)


if __name__ == "__main__":
    unittest.main(verbosity=2)
