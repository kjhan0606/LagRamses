import unittest

import numpy as np
from mhongoose_transfer import operator,fit_score,replay,analyze
from mhongoose_envelopes import FAMILIES
from mhongoose_odd import OBJECTS


class Transfer(unittest.TestCase):
    def test_rank_and_fixed_threshold(self):
        radial = operator()
        q = np.tile(radial@np.arange(13.),(2,1))
        h = np.zeros_like(q)
        support = np.ones(9,bool)
        fit = fit_score(q,h,support,range(18),np.eye(18))
        self.assertEqual(fit["rank"],11)
        self.assertEqual(replay(fit,q,h,support)[0],"held")
        self.assertEqual(replay(fit,-q,h,support)[0],"lost")
        support[0] = False
        self.assertEqual(replay(fit,q,h,support)[0],"missing")

    def test_overlap(self):
        q = np.ones((2,18))
        h = np.array([np.zeros(18),np.ones(18)*2])
        fit = fit_score(q,h,np.ones(9,bool),range(9),np.eye(18))
        self.assertEqual(fit["status"],"abstain")
        self.assertLess(fit["gap_upper_kms"],1e-9)

    def test_subsets(self):
        groups = [dict(galaxy=g,origin=c,mesh=m,ml=ml,map=b) for g in OBJECTS
                  for c in ("p3","kin") for b in ("r00","r10") for m in (256,512) for ml in (.5,.7)]
        models = ["qumond","empirical",*FAMILIES["halo"]]
        x = np.zeros((48,2,20,3,2,9))
        x[:,:,0,2] = (operator()@np.arange(13.)).reshape(2,9)
        masks = np.zeros((48,9),bool)
        masks[0,0] = True
        data = (groups,models,x,np.zeros((48,2,20),bool),masks,
                np.tile(np.eye(18),(48,1,1)),np.zeros((48,2,9)))
        results = list(analyze(data))
        self.assertEqual(len(results),243)
        self.assertTrue(all(row["status"]=="no_common_triplets" for row,_ in results))


if __name__=="__main__":
    unittest.main()
