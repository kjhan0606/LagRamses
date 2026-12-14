import unittest

import numpy as np

from ddo154_hoffman import propose


class Candidates(unittest.TestCase):
    def test_circle_and_bar(self):
        y,x = np.indices((792,612))
        for col in (1,11,27):
            cx = round(132+14.9*col)
            ink = abs(np.hypot(x-cx,y-342)-2.8)<.6
            ink[330:355,cx] = True
            ink[330,cx-3:cx+4] = True
            ink[354,cx-3:cx+4] = True
            best = propose(ink,col,0,60)[0]
            self.assertAlmostEqual(best["radius_arcsec"],cx-132,delta=.5)
            self.assertAlmostEqual(best["ordinate"],30.,delta=.11)

    def test_missing_and_blended(self):
        y,x = np.indices((792,612))
        self.assertEqual(propose(x<0,5,50,80),[])
        ink = (abs(np.hypot(x-206,y-252)-2.8)<.6)|(abs(np.hypot(x-206,y-266)-2.8)<.6)
        candidates = propose(ink,5,50,80)
        self.assertTrue(all(any(abs(c["ordinate"]-v)<.1 for c in candidates) for v in (74.,72.6)))
