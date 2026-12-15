from fractions import Fraction as F
import unittest
from ngc1744_overlap import solve_columns, witness


class Overlap(unittest.TestCase):
    def test_mixture(self):
        left = {"a":[F(0),F(1)], "b":[F(1),F(0)]}
        right = {"c":[F(1,3),F(2,3)]}
        result = witness(left,right)
        self.assertEqual(result["weights"],{"a":"2/3","b":"1/3","c":"1"})
        self.assertEqual(result["common_kms"],["1/3","2/3"])
        self.assertEqual(witness(left,{"d":[F(0),F(0)]})["status"],"no_candidate")

    def test_reject_near_match(self):
        with self.assertRaises(ArithmeticError):
            solve_columns([[F(1), F(1)]],[F(1), F(1)+F(1,10**30)])

    def test_reject_negative(self):
        with self.assertRaises(ArithmeticError):
            solve_columns([[F(1)]],[F(-1)])
