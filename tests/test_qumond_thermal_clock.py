import unittest
import numpy as np
from qumond_thermal_clock import durations


class Integral(unittest.TestCase):
    def test_coverage_and_endpoint(self):
        s="[RAR_FRW_CLOCK] level=3 end=1. dt= 1. seconds=2. endpoint_seconds=4."
        args=([3],np.array([1.]),np.array([1.]),[1.,2.],3.08e19,[2/(365.25*86400*1.e9)])
        self.assertEqual(durations(s,*args)[0][0],2.)
        for bad in [s+s,s+"\n"+s,s.replace("seconds=2.","seconds=4."),s.replace("level=3","level=4")]:
            with self.assertRaises(ValueError):
                durations(bad,*args)
