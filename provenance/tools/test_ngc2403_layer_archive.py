"""Consistency checks for the independent extrema saved by Grammar."""
import json
import unittest
from pathlib import Path


class LayerArchive(unittest.TestCase):
    def test_nested_constraints(self):
        path = Path(__file__).resolve().parents[1]/"results/ngc2403_dark_layers_1751291/layers.json"
        if not path.is_file():
            self.skipTest("Grammar archive pending")
        self.validate(json.loads(path.read_text()))

    def test_synthetic(self):
        rows = [dict(grid=[box,dx],ml=ml,tolerance_m_s2=tol*1e-12,extended=e,
                     shell_kpc=[a,b],**{k:dict(error_m_s2=0.,ml=.6,
                     minimum_msun=(b-a)*1e6,dual_msun=(b-a)*1e6) for k in ("near","difference")})
                for box,dx in [(64,.125),(128,.125),(256,.125),(64,.0625),(128,.0625)]
                for ml in (.5,.7) for tol in (4,8,12) for e in (False,True)
                for a,b in [(2,8),(8,16),(2,16)]]
        self.validate(rows)
        rows[-1]["near"].update(minimum_msun=1e9,dual_msun=1e9)
        with self.assertRaises(AssertionError):
            self.validate(rows)

    def validate(self,rows):
        self.assertEqual(len(rows),180)
        values = {}
        for row in rows:
            grid = tuple(row["grid"])
            ml = row["ml"]
            tol = round(row["tolerance_m_s2"]*1e12)
            ext = row["extended"]
            shell = tuple(row["shell_kpc"])
            for field in ("near","difference"):
                r = row[field]
                self.assertLessEqual(r["error_m_s2"],row["tolerance_m_s2"]+1e-18)
                self.assertTrue(.49999999 <= r["ml"] <= .70000001)
                value = r["minimum_msun"]
                self.assertAlmostEqual(value,r["dual_msun"],delta=100.)
                self.assertGreaterEqual(value,-100.)
                values[grid,ml,tol,ext,shell,field] = value
        self.assertEqual(len(values),360)
        for (g,m,t,e,s,k),v in values.items():
            if e:
                self.assertLessEqual(v,values[g,m,t,False,s,k]+100.)
            if t>4:
                self.assertLessEqual(v,values[g,m,t-4,e,s,k]+100.)
            if k=="difference":
                self.assertLessEqual(v,values[g,m,t,e,s,"near"]+100.)
            if s==(2,16):
                # The optima for distinct apertures need not have the same weights.
                self.assertGreaterEqual(v+200.,values[g,m,t,e,(2,8),k]+values[g,m,t,e,(8,16),k])
