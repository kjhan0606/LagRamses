import unittest
from copy import deepcopy
from test_rar_one_pair import inputs
from rar_pair_recovery import register,evaluate,freeze,fingerprint,unique


class Recovery(unittest.TestCase):
    def setUp(self):
        self.data,simple = inputs()
        self.lock = freeze(self.data)
        self.h = {k:simple.tolist() for k in self.data["cases"]}
        self.q = {k:deepcopy(c["qumond_m_s2"]) for k,c in self.data["cases"].items()}
        self.family = dict(provenance="fixture",lock_sha256=fingerprint(self.lock),models={"smooth":self.h})
        self.roster = [dict(id=str(i),noise_id="n"+str(i),scenario="fixture",truth=t) for i,t in
                       enumerate(("qumond","qumond","halo","halo","smooth_null"))]
        self.setup_plan()

    def setup_plan(self):
        self.plan = register(self.data,self.lock,self.family,self.roster)
        self.rows = dict(plan_sha256=fingerprint(self.plan),
                         records={"0":{"total_m_s2":self.q},"1":{"failure":"fit did not converge"},
                                  "2":{"total_m_s2":self.q},"3":{"total_m_s2":self.h},
                                  "4":{"total_m_s2":self.h}})

    def score(self):
        return evaluate(self.data,self.lock,self.family,self.plan,self.rows)

    def test_denominators(self):
        groups = self.score()["scenarios"]["fixture"]
        self.assertEqual(groups["qumond"]["rates"]["failed"],.5)
        self.assertEqual(groups["halo"]["rates"]["qumond"],.5)
        self.assertEqual(groups["smooth_null"]["rates"]["halo"],1.)
        self.assertEqual(groups["qumond"]["decision_fraction"],.5)

    def test_mixed_and_no_clearance(self):
        mixed = dict(self.h,base=self.q["base"])
        self.rows["records"]["2"]["total_m_s2"] = mixed
        self.assertEqual(self.score()["outcomes"]["2"]["outcome"],"abstain")
        self.family["models"]["mimic"] = self.q
        self.setup_plan()
        self.assertEqual(self.score()["outcomes"]["0"]["reason"],"no_registered_clearance")

    def test_inconsistent_roster(self):
        self.roster[1]["noise_id"]="n0"
        with self.assertRaises(ValueError):
            self.setup_plan()
        with self.assertRaises(ValueError):
            unique([("a",1),("a",2)])

    def test_no_dropped_failures(self):
        del self.rows["records"]["1"]
        with self.assertRaises(ValueError):
            self.score()

    def test_no_retuning(self):
        self.plan = deepcopy(self.plan)
        self.plan["prediction"]["half_width_dex"] *= 10
        self.rows["plan_sha256"] = fingerprint(self.plan)
        with self.assertRaises(ValueError):
            self.score()

    def test_halo_cannot_switch_across_reductions(self):
        other = deepcopy(self.h)
        for profile in other.values():
            profile[4] *= 10**(-.02)
        self.family["models"]["second"] = other
        self.setup_plan()
        self.rows["records"]["3"]["total_m_s2"] = dict(self.h,base=other["base"])
        self.assertEqual(self.score()["outcomes"]["3"]["reason"],"no_common_profile")

    def test_no_signed_pair(self):
        for profile in self.data["cases"].values():
            profile["qumond_m_s2"] = self.h["base"]
        self.lock = freeze(self.data)
        self.family = None
        self.setup_plan()
        self.assertEqual(self.score()["outcomes"]["0"]["reason"],"no_signed_pair")

    def test_selected_nonpositive(self):
        self.q["base"][4] = 0
        self.assertEqual(self.score()["outcomes"]["0"]["outcome"],"failed")
