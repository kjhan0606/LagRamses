"""Controlled baryonic matches and independent alternative profiles."""
from copy import deepcopy
import json
import unittest

import numpy as np

from rar_one_pair import freeze, fingerprint, compare


def inputs():
    g = np.full(7,1.e-10)
    simple = g*(.5+np.sqrt(.25+1.2e-10/g))
    data = dict(radii_kpc=[1.,2.,4.,8.,16.,32.,64.],tolerance_dex=0.,minimum_spacing_kpc=.5,
                a0_m_s2=1.2e-10,error_multiplier=1.,
                log10_acceleration_covariance_dex2=(1.e-6*np.eye(7)).tolist(), cases={})
    for name,amp in (("base",.03),("fine",.02)):
        q = simple.copy()
        q[4] *= 10**amp
        data["cases"][name] = dict(baryon_m_s2=g.tolist(),qumond_m_s2=q.tolist())
    return data, simple


class Locked(unittest.TestCase):
    def test_frozen_choice_and_mimic(self):
        data, simple = inputs()
        lock = json.loads(json.dumps(freeze(data),allow_nan=False))
        choice = lock["choice"]
        self.assertEqual(choice["indices"],list(range(6)))
        self.assertEqual(choice["direction"],1)
        self.assertAlmostEqual(choice["score"],.02/(np.sqrt(3)*.001))
        family = dict(provenance="synthetic", lock_sha256=fingerprint(lock),
                      models={"smooth":{k:simple.tolist() for k in data["cases"]}})
        out = compare(data,lock,family)
        self.assertTrue(out["passes_supplied_family"])
        self.assertAlmostEqual(out["signed_clearance_dex"],.02-2*np.sqrt(3)*.001)
        family["models"]["mimic"] = {k:c["qumond_m_s2"] for k,c in data["cases"].items()}
        out = compare(data,lock,family)
        self.assertFalse(out["passes_supplied_family"])
        self.assertTrue(out["intervals_overlap"])
        self.assertEqual(freeze(data),lock)
        changed = deepcopy(lock)
        changed["choice"]["direction"] = -1
        with self.assertRaisesRegex(ValueError,"lock"):
            compare(data,changed,family)
        data["tolerance_dex"] = .1
        with self.assertRaisesRegex(ValueError,"lock"):
            compare(data,lock,family)

    def test_no_rescue_from_wrong_direction(self):
        data, simple = inputs()
        for c in data["cases"].values():
            c["qumond_m_s2"][4] = simple[4]*10**(-.03)
        lock = freeze(data)
        self.assertEqual(lock["choice"]["direction"],-1)
        simple[4] *= 10**(-.06)
        family = dict(provenance="synthetic",lock_sha256=fingerprint(lock),
                      models={"overshoot":{k:simple.tolist() for k in data["cases"]}})
        out = compare(data,lock,family)
        self.assertFalse(out["intervals_overlap"])
        self.assertFalse(out["passes_supplied_family"])
        del family["models"]["overshoot"]["fine"]
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            compare(data,lock,family)

    def test_selection_uses_no_other_fields(self):
        data, simple = inputs()
        data["cases"]["base"]["qumond_m_s2"][4] = simple[4]*10**(-.03)
        self.assertIsNone(freeze(data)["choice"])
        data["cases"]["fine"]["vobs"] = []
        with self.assertRaisesRegex(ValueError,"Only baryons"):
            freeze(data)
