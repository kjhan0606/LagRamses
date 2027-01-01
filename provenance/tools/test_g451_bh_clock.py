from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import g451_bh_clock as c


class CsvTest(unittest.TestCase):
    def parse(self, data):
        with TemporaryDirectory() as d:
            p = Path(d)/"sink_log.csv"
            p.write_text(data)
            return c.sink_history(p)

    def test_display_intervals(self):
        row = "4,0.026,37.4,1,  1.904679E+06,0,0,0,0,0\n"
        a = self.parse(row)[4,1]
        b = self.parse(row.replace("1.904679E+06","9.999992E+05"))[4,1]
        self.assertEqual((a[1],b[1]),(.5,.05))
        with self.assertRaises(ValueError):
            self.parse(row+row)
        with self.assertRaises(ValueError):
            self.parse(row.replace("679","67"))

    def test_gross_and_net_are_distinct(self):
        a,b = (100.,.5,0.,0.),(190.,.5,0.,0.)
        self.assertTrue(c.interval(a,b,90,c.CSV_SOLAR)["within_printed_precision"])
        self.assertFalse(c.interval(a,b,100,c.CSV_SOLAR)["within_printed_precision"])
        self.assertNotEqual(c.interval(a,b,90,c.CSV_SOLAR)["net_mass_msun"],90)

    def test_both_arms_must_pass(self):
        step = dict(in_saved_interval=True,net_code=[1.,1.],growth=[
            {"within_printed_precision":True}, {"within_printed_precision":True}])
        reports = {"l":dict(steps=[step,dict(in_saved_interval=False)],before_feedback_net_code=1.)}
        c.validate(reports)
        step["growth"][1]["within_printed_precision"] = False
        with self.assertRaises(ValueError):
            c.validate(reports)
        step["growth"][1]["within_printed_precision"] = True
        step["net_code"][1] = 2.
        with self.assertRaises(ValueError):
            c.validate(reports)
