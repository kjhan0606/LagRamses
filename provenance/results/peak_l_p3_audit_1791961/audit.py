"""Audit rank-local source records independently of the gas and sink totals."""
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
from check_qumond_cosmo_step import records


MASS = float(np.float32(.315))*1.88e-29*(float(np.float32(67.36))/100)**2*(16*3.08e24)**3
C = 2.99792458e10
check = np.testing.assert_allclose


def stellar(logs):
    by_rank, metals, heat, expected = {}, [], [], []
    max_element, max_mass = 0., 0.
    for rank, text in enumerate(logs, 1):
        p = records(text, 'RAR_POPIII_V1', 12)
        c = records(text, 'RAR_STELLAR_COMMIT_V1', 28)
        elements = records(text, 'RAR_STELLAR_ELEMENT_V1', 9)
        assert all(np.all(t[:, 0] == rank) for t in (p, c, elements))
        keys = {tuple(r[:5]):r for r in c}
        assert len(keys) == len(c) and len(elements) == 11*len(c)
        for i, row in enumerate(c):
            assert row[6] >= 0 and row[10] >= 0 and 0 <= row[15] <= row[10]*(1+1e-8)
            assert math.isclose(row[6], row[10], abs_tol=1e-18, rel_tol=1e-8)
            max_mass = max(max_mass, abs(row[6]-row[10]))
            for k, e in enumerate(elements[11*i:11*i+11]):
                np.testing.assert_array_equal(e[:5], row[:5])
                assert e[5] == k+1 and e[6] == k+7 and min(e[7:]) >= 0
                assert math.isclose(e[7], e[8], rel_tol=1e-8)
                assert math.isclose(e[8], row[16+k], rel_tol=1e-12, abs_tol=1e-25)
                if e[7]:
                    max_element = max(max_element, abs(e[8]/e[7]-1))
        positive = 0
        for event in p:
            g = keys.pop(tuple(event[:5]))
            assert 0 <= event[5] < event[6] and min(event[7:]) >= 0
            assert (event[8] > 0) == (event[9] > 0)
            if event[8] == 0:
                assert not g[10:15].any()
                continue
            positive += 1
            assert g[10] > 0 and math.isclose(event[8], g[10]*g[7], rel_tol=1e-8)
            energy = (g[14] - math.fsum(v*v for v in g[11:14])/(2*g[10])) * g[9]
            assert math.isclose(energy, event[9], rel_tol=1e-7)
            heat.append(energy)
            expected.append(event[9])
            metals.append(g[15]*g[7])
        by_rank[rank] = dict(primordial=len(p), positive=positive, all_commits=len(c),
                             elements=len(elements), return_msun=math.fsum(p[:,8]))
    assert sum(r['positive'] > 0 for r in by_rank.values()) >= 2
    return dict(ranks=by_rank, primordial=sum(r['primordial'] for r in by_rank.values()),
                positive=len(heat), all_commits=sum(r['all_commits'] for r in by_rank.values()),
                elements=sum(r['elements'] for r in by_rank.values()),
                return_msun=math.fsum(r['return_msun'] for r in by_rank.values()),
                primordial_metal_msun=math.fsum(metals), injected_erg=math.fsum(expected),
                measured_erg=math.fsum(heat), max_mass_error_code=max_mass,
                max_element_relative_error=max_element)


def inventory(text, label):
    x = records(re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1', text),
                'RAR_GLOBAL_INVENTORY_V1'+label, 33)
    np.testing.assert_array_equal(x[:,0], np.arange(5))
    assert np.all(x[:,2] == 18) and np.all(x[:,32] == 1) and np.all(x[:,22] == 960)
    return x


def audit(root, mode):
    logs = [(root/mode/f'rank_{i}.log').read_text() for i in range(8)]
    stars = stellar(logs)
    pre, post = [inventory(logs[0], label+'_agn') for label in ('before','after')]
    np.testing.assert_array_equal(np.delete(pre,7,axis=1), np.delete(post,7,axis=1))
    delta = post[:,7]-pre[:,7]
    scale = MASS*(16*1e5*float(np.float32(67.36))/pre[:,1])**2
    acc = np.vstack([records(t, 'RAR_NATIVE_SINK_ACCRETION_V1', 50) for t in logs])
    assert len(acc) and (acc[:,3]==1).all() and (acc[:,4]==18).all() and (acc[:,7]>=0).all()
    assert np.isin(acc[:,0], np.arange(5)).all()
    check(acc[:,6], 2.**(-3*acc[:,1]), rtol=1e-13, atol=0)
    check(acc[:,9], .1, rtol=0, atol=0)
    check(acc[:,8], .9*acc[:,7], rtol=1e-12, atol=0)
    check(acc[:,10], .1*acc[:,7]*MASS*C**2, rtol=1e-10, atol=0)
    x, y = acc[:,11:29], acc[:,29:47]
    assert (x[:,0]>0).all() and (y[:,0]>0).all()
    check((x[:,0]-y[:,0])*acc[:,6], acc[:,7], atol=5e-19, rtol=1e-8)
    check(y,x*(1-acc[:,7:8]/acc[:,6:7]/x[:,:1]),rtol=1e-12,atol=1e-25)
    check(acc[:,47:],acc[:,8:9]*x[:,1:4]/x[:,:1],rtol=1e-12,atol=1e-25)
    def cumulative(col):
        return np.array([math.fsum(acc[acc[:,0]<k,col]) for k in range(5)])
    accepted, radiation = cumulative(8), cumulative(10)
    check(pre[:,27], pre[:,28], rtol=1e-10, atol=1e-19)
    check(pre[:,28], 1e-8+accepted, rtol=1e-10, atol=1e-19)
    total = pre[:,3]+pre[:,25]+pre[:,28]+radiation/(MASS*C**2)
    check(total,total[0],rtol=0,atol=1.e-12)
    received = [[] for _ in range(5)]
    for rank, text in enumerate(logs, 1):
        commits = records(text, 'RAR_AGN_COMMIT_V1', 27)
        places = records(text, 'RAR_AGN_LOCATION_V1', 23)
        assert len(commits)==len(places)
        for c, p in zip(commits,places):
            assert c[0]==p[0]==rank and c[1]==p[1] and c[2]==p[6]
            np.testing.assert_array_equal(c[3:9],p[12:18])
            np.testing.assert_array_equal(c[9:14],p[18:23])
            assert not c[3:7].any() and not c[9:13].any() and not c[14:].any()
            assert c[8]==0 and c[7]>=0 and math.isclose(c[7], c[13], abs_tol=1e-23, rel_tol=1e-10)
            k, = np.flatnonzero(np.isclose(pre[:,1],p[2],atol=0,rtol=1e-12))
            received[k].append(c[13])
    check(delta,[math.fsum(row) for row in received],atol=2e-23,rtol=1e-10)
    if mode=='on':
        assert np.any(delta > 0)
        check(delta*scale, .15*.1*np.diff(np.r_[0,accepted])*MASS*3e10**2,rtol=1e-8,atol=1e40)
    else:
        assert not np.any(delta) and not any(received)
    result = dict(stars=stars, aexp=pre[:,1].tolist(), star_count=pre[:,24].tolist(),
                  black_hole_code_mass=pre[:,28].tolist(), cumulative_radiation_erg=radiation.tolist(),
                  agn_heat_erg=(delta*scale).tolist(), max_mass_drift_code=float(max(abs(total-total[0]))),
                  excluded_terminal_accretion_rows=int(sum(acc[:,0]==4)))
    return pre, acc, result


if __name__ == '__main__':
    assert sys.flags.optimize==0
    root = Path(sys.argv[1])
    x, a, off = audit(root,'off')
    y, b, on = audit(root,'on')
    k = int(np.flatnonzero(np.array(on['agn_heat_erg'])>0)[0])
    np.testing.assert_array_equal(x[:k+1],y[:k+1])
    np.testing.assert_array_equal(a[a[:,0]<k],b[b[:,0]<k])
    frac = on['agn_heat_erg'][k]/on['cumulative_radiation_erg'][k]
    print(json.dumps(dict(off=off,on=on,first_step=k,first_heat_to_radiation=frac),
                     indent=2,allow_nan=False))
