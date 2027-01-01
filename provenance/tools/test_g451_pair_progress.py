"""Check the G451 synchronization and the use of the two model clocks."""
from datetime import datetime, timedelta
import math
import unittest
from g451_l12_restart_status import JOBS, progress
from g451_pair_progress import schedule, predict


NOW = datetime.fromisoformat('2027-01-02T03:00:00+09:00')


def sample():
    report = dict(as_of=NOW.isoformat())
    for m,(job, name, z, ranks, start, initial, sha) in JOBS.items():
        rows = [dict(step=start+i, a=initial*math.exp(.001*i), run_s=80*i) for i in range(1,15)]
        p = progress(m,rows,50000,NOW,1120)
        p['windows'] = {str(k):v for k,v in p['windows'].items()}
        report[m] = dict(p, job=job, deck_sha256=sha, target_z=z, state='RUNNING')
    return report


class PairClock(unittest.TestCase):
    def test_rates(self):
        s = sample()
        view = predict(s)['12'][0]['integrations']
        self.assertEqual(view['l39_29']['steps'], math.ceil(math.log(40/30)/.001))
        self.assertEqual(view['l29_24']['steps'], math.ceil(math.log(30/25)/.001))
        self.assertLess(view['q29_24']['steps'], view['l29_24']['steps'])
        self.assertLess(view['q29_24']['solver_hours'],view['l29_24']['solver_hours'])

    def test_late_qumond(self):
        s = sample()
        later = NOW+timedelta(hours=20)
        s['q']['windows']['4']['projected_epoch_kst'] = [later.isoformat()]*2
        a,b = predict(s)['4']
        early, late = [x['projected_kst'][0] for x in (a,b)]
        self.assertEqual(early['both29'],late['both29'])
        self.assertEqual(early['both29'],later.isoformat())
        self.assertEqual(datetime.fromisoformat(late['both24'])-datetime.fromisoformat(early['both24']),
                         timedelta(hours=1))

    def test_late_lcdm(self):
        s = sample()
        s['q']['windows']['4']['projected_epoch_kst'] = [NOW.isoformat()]*2
        a,b = predict(s)['4']
        early,late = [x['projected_kst'][0] for x in (a,b)]
        self.assertEqual(early['both29'],early['l29'])
        self.assertEqual(early['q29'],late['q29'])
        self.assertEqual(datetime.fromisoformat(late['both24'])-datetime.fromisoformat(early['both24']),
                         timedelta(hours=2))

    def test_unsafe(self):
        for k,v in [('step_margin',-1),('minimum_wall_margin_s',0),('seconds_per_update',1e5),
                    ('clock_per_update',math.nan),('clock_per_update',1e-6)]:
            s = sample()
            s['q']['windows']['12'][k] = v
            with self.assertRaises(ValueError):
                schedule(s,12)
        s = sample()
        s['l']['deck_sha256'] = 'wrong'
        with self.assertRaises(ValueError):
            schedule(s,12)
