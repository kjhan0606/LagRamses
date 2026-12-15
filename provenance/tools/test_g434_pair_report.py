from unittest import TestCase
from lcdm_g434_pair_report import leaves, paired


class Census(TestCase):
    def test_refined(self):
        grid = {8:8**7,9:1,10:1,11:1,12:1}
        a = leaves(grid)
        b = leaves(dict(grid, **{"13":1}))
        self.assertEqual((a[12],b[12],b[13]),(8,7,8))
        self.assertEqual(sum(b.values())-sum(a.values()),7)
        for k,v in [(8,1),(10,9),(12,0)]:
            with self.assertRaises(ValueError):
                leaves({**grid,k:v})

    def test_not_matched(self):
        a = dict(initial={},density={},phase=[],clocks=[],rank_signatures=[])
        for key in a:
            with self.assertRaisesRegex(ValueError,key):
                paired(a,{**a,key:None})
