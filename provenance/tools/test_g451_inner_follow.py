"""Check the fixed choice of pairs and the successive gas mass denominators."""
import json
import unittest
from unittest.mock import mock_open, patch
from g451_inner_follow import measure
from g451_inner_follow import check_epoch, groups, history, mass


class Checks(unittest.TestCase):
    def test_membership(self):
        self.assertEqual(groups(dict(ids=[[1, 2]], n=1), {1, 3}, {1, 3, 4}),
                         dict(target={1}, control={2}, unmatched={3}))

    def test_repeated_control(self):
        with self.assertRaises(ValueError):
            groups(dict(ids=[[1, 2], [3, 2]], n=2), {1, 3}, {1, 3, 4})

    def test_excluded_control(self):
        with self.assertRaises(ValueError):
            groups(dict(ids=[[1, 4]], n=1), {1, 3}, {1, 3, 4})

    def test_denominator(self):
        self.assertEqual(history(8, 10, 15),
                         {"z99_to_z49": 25., "z49_to_z39": 50., "z99_to_z39": 87.5})

    def test_bad_cell(self):
        with self.assertRaises(ValueError):
            mass({1: {"l_l": "NaN"}}, "l_l", {1})

    def test_pair_history(self):
        old = {i: dict(inner=str(int(i < 175)), l_initial="8", l_fixed="10", l_l="10")
               for i in range(2015)}
        new = {i: dict(row, l_fixed="10", l_l="15" if i < 175 else "10")
               for i, row in old.items()}
        catalogue = "group,parent_id,flag\n" + "".join(f"451,{i},1\n" for i in range(223))
        rates = {"growth_pct": {k: [25., 0.] for k in ("fixed", "own")}}
        pairs = [dict(selection="intersection", width=w, n=n, ids=[[i, 500+i] for i in range(n)],
                      target=rates, control=rates, unmatched=rates)
                 for w, n in ((.05, 111), (.10, 148), (.20, 161))]
        with (patch("g451_inner_follow.read", side_effect=[old, new]),
              patch("builtins.open", mock_open(read_data=catalogue)),
              patch("g451_inner_follow.Path.read_text", return_value=json.dumps({"lq": pairs}))):
            result = measure("l")
        self.assertEqual(len(result), 6)
        for row in result:
            self.assertEqual(row["inner_minus_control_pp"]["z49_to_z39"],
                             50. if row["frame"] == "own" else 0.)

    def test_epoch(self):
        fields = {m: {"aexp": .025} for m in "lq"}
        check_epoch(dict(stage="z39", tracer=fields))
        fields["l"]["aexp"] = .02
        with self.assertRaises(ValueError):
            check_epoch(dict(stage="z39", tracer=fields))


if __name__ == "__main__":
    unittest.main()
