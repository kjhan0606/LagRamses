"""Scheduling checks using the compact G451 controller receipts."""
import unittest
from pathlib import Path

from g451_chain_capacity import report, schedule
from g451_rank_epoch import FIXED_EPOCHS, saved_step_limit, step_limit


class Capacity(unittest.TestCase):
    def test_measurements_and_stress(self):
        results = report(Path(__file__).resolve().parents[1]/'results')
        baseline = results['unchanged']
        self.assertIsNone(baseline['first_controller_limit'])
        self.assertEqual(set(baseline['legs'][0]['models']), {'l'})
        self.assertEqual(baseline['legs'][0]['models']['l']['wall_hours'], 10)
        self.assertEqual(baseline['legs'][-1]['to_z'], 0)
        for n in ('4', '12'):
            elapsed = 0.
            for leg in baseline['legs']:
                elapsed += max(r['windows'][n]['hours'] for r in leg['models'].values())
                self.assertEqual(leg['elapsed_hours'][n], elapsed)
        small = results['shorter_steps']
        self.assertEqual(small['first_controller_limit'], dict(source=14, target=9, model='l'))
        self.assertIsNone(small['legs'][-1]['elapsed_hours'])
        revised = results['revised_shorter_steps']
        self.assertIsNone(revised['first_controller_limit'])
        for a, b in zip(small['legs'], revised['legs'], strict=True):
            for model, row in a['models'].items():
                new = b['models'][model]
                if a['from_z'] == 14 and model == 'l':
                    self.assertEqual(new['windows']['12']['steps'], 564)
                    self.assertEqual(row['windows']['12']['hours'], new['windows']['12']['hours'])
                    self.assertFalse(row['fits'])
                    self.assertTrue(new['fits'])
                else:
                    self.assertEqual(row, new)
        self.assertEqual(results['doubled_cost']['first_controller_limit'],
                         dict(source=39, target=29, model='l'))

    def test_only_one_allowed_change(self):
        for route in FIXED_EPOCHS:
            for m in 'lq':
                expected = 1024 if route in ('same7', 'same4', 'same3', 'same2', 'same1') else 512
                self.assertEqual(saved_step_limit(dict(route=route),m), expected)
                self.assertEqual(step_limit(route,m), 1024 if (route,m)==('same14','l') else expected)
                for n in (512, 1024, 1024., 1025, None):
                    policy = dict(route=route, coarse_step_limit=n)
                    if type(n) is int and n == 1024 and (route,m)==('same14','l'):
                        self.assertEqual(saved_step_limit(policy,m), 1024)
                    else:
                        with self.assertRaises(ValueError):
                            saved_step_limit(policy,m)

    def test_invalid_clock(self):
        for invalid in (0, -1, float('nan')):
            with self.assertRaises(ValueError):
                schedule({'l':dict(overhead_proxy_s=10., rates={'4':{}, '12':{}})}, advance_factor=invalid)


if __name__ == '__main__':
    unittest.main()
