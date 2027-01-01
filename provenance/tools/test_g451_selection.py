"""Synthetic catalogues for the tracer sensitivity of G451 centre selection."""
from copy import deepcopy
import json
import math
import unittest

from g451_selection import centre_limits, selection_limits


def candidate(key, mass, tag, x=.99):
    return dict(first_star_id=key, stellar_mass_msun=mass, centre_box=[x,.5,.5],
                g451_gas_aperture=dict(half_width_proper_kpc=1., mass_fraction=tag))


def catalogue(rows, selected=None):
    return dict(stellar_centres=rows, selected=selected)


class SelectionTests(unittest.TestCase):
    def test_strict_cut_and_periodic_displacement(self):
        a = candidate(1, 200., .5, .01)
        b = candidate(2, 100., .6)
        c = candidate(3, 90., .6)
        d = candidate(4, 80., .8)
        result = centre_limits(catalogue([d,c,b,a], b), 100.)
        self.assertEqual(result["threshold_interval"], [.5,.6])
        self.assertEqual(result["just_below_lower"]["first_star_id"], 1)
        self.assertAlmostEqual(result["just_below_lower"]["displacement_proper_kpc"], 2.)
        self.assertEqual(result["at_upper"]["first_star_id"], 4)
        self.assertEqual(result["untagged_fraction_to_tie"], 0.)

    def test_competitor_can_be_less_massive_than_first_in_catalogue(self):
        a, b, c = candidate(4,150.,.1), candidate(2,110.,.4), candidate(3,110.,.9)
        result = centre_limits(catalogue([a,c,b],c),100.)
        self.assertEqual(result["threshold_interval"], [.4,.9])
        self.assertEqual(result["just_below_lower"]["first_star_id"],2)
        self.assertAlmostEqual(result["untagged_fraction_to_tie"],1./6)
        self.assertIsNone(result["at_upper"])

    def test_no_other_candidate_can_displace_the_most_massive(self):
        a = candidate(1,1.,1.)
        result = centre_limits(catalogue([a],a),100.)
        self.assertEqual(result["threshold_interval"], [0.,1.])
        self.assertIsNone(result["untagged_fraction_to_tie"])

    def test_unselected_is_not_a_match(self):
        empty = centre_limits(catalogue([]),100.)
        self.assertIsNone(empty["selected"])
        self.assertIsNone(empty["untagged_fraction_to_tie"])
        a = centre_limits(catalogue([candidate(1,2.,0.)]),100.)
        self.assertEqual(a["untagged_fraction_to_tie"],.5)
        self.assertIsNone(a["just_below_lower"])

    def test_four_independent_catalogues(self):
        models = {m:{k:dict(box_kpc=100.) for k in ("l12","l13")} for m in "lq"}
        a = candidate(8,1.,.91)
        b = candidate(8,1.,.55)
        high = catalogue([a,candidate(1,3.,.49)],a)
        low = catalogue([b,candidate(2,5.,.3)],b)
        data = {"l12":dict(models=dict(l=low,q=low)), "l13":dict(models=dict(l=high,q=low))}
        original = deepcopy(data)
        result = selection_limits(data,models)
        self.assertEqual(data,original)
        self.assertTrue(result["all_four_selected"])
        self.assertEqual(result["common_threshold_interval"],[.49,.55])
        self.assertEqual(result["lower_changes_below"],[["l13","l"]])
        self.assertEqual(len(result["upper_changes_at"]),3)
        self.assertAlmostEqual(result["minimum_untagged_fraction_to_tie"],1/51)
        data["l12"]["models"]["q"] = catalogue([])
        self.assertFalse(selection_limits(data,models)["all_four_selected"])
        json.dumps(result,allow_nan=False)

    def test_invalid_input(self):
        a = candidate(1,1.,.8)
        for data in (catalogue([a]), catalogue([a,a],a), catalogue([candidate(2,1.,math.nan)]),
                     catalogue([candidate(2,1.,1.1)]), catalogue([candidate(1,-1.,.1)])):
            with self.assertRaises(ValueError):
                centre_limits(data,100.)
