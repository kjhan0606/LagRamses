"""Recorded L12 regression and synthetic changes of refinement within a coarse step."""
import gzip
import json
import unittest

from lcdm_g434_stellar_history import HUBBLE_SECONDS, history, interval
from lcdm_g434_stellar_start import archive


def synthetic(refined):
    calls,records,ticks=[],[],[]
    def a(t):
        return .01+t*.0001

    def emit(level,t,dt):
        if level<12 or (level==12 and t in refined):
            parts=1 if level==8 else 2
            for k in range(parts):
                emit(level+1,t+k*dt//parts,dt//parts)
        else:
            ticks.append((len(ticks),t,dt))
        end=t+dt
        leaves=8**8 if level==8 else 8
        if level<12 or (level==12 and t in refined):
            leaves-=1
        calls.append(dict(level=level,aexp=a(end),time_code=end,leaf_updates=leaves))
        records.append(dict(level=level,end=end,dt=dt,
                            seconds=HUBBLE_SECONDS*sum(a(i+.5)**2 for i in range(t,end)),
                            endpoint_seconds=HUBBLE_SECONDS*dt*a(end)**2))

    emit(8,0,16)
    return calls,records,ticks+[(len(ticks),16,1)],a(0)


class AdaptiveHistory(unittest.TestCase):
    def test_last_descent(self):
        for refined in (set(),{0},{6,8},{14},{0,14},set(range(0,16,2))):
            live=interval(*synthetic(refined))
            self.assertEqual(13 in live,14 in refined)
            self.assertEqual(sum(live.values()),8**8+28+7*(14 in refined))

    def test_reject(self):
        for fault in ("missing","extra","energy_clock","volume","tick","order"):
            with self.subTest(fault=fault), self.assertRaises(ValueError):
                c,r,t,a=synthetic({0,14})
                if fault=="missing":
                    del c[0],r[0]
                if fault=="extra":
                    c.append(c[0])
                    r.append(r[0])
                if fault=="energy_clock":
                    r[0]["seconds"]*=1.001
                if fault=="volume":
                    c[-6]["leaf_updates"]-=1
                if fault=="tick":
                    del t[0]
                if fault=="order":
                    c[1],c[2]=c[2],c[1]
                interval(c,r,t,a)

    def test_recorded_three(self):
        root=archive/"lcdm_g434_stellar_start_1752802/zoom"
        log=gzip.decompress((root/"run.log.gz").read_bytes()).decode()
        ref=json.loads((archive/"lcdm_g434_stellar_start_1752536/recheck_1752793/audit.json").read_text())
        expected=json.loads((root/"audit.json").read_text())
        for mode in (False,True):
            result=history(log,ref,allow_l13=mode)
            self.assertEqual(json.loads(json.dumps(result)),expected)
