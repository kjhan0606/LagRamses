"""Audit both paths through the five measured medians without importing the solver."""
import csv
import json
import math
from pathlib import Path

assert __debug__


def read(path):
    return json.loads(Path(path).read_text())


def verify():
    output = read('terms.json')
    tables = {'step621': read('../g451_parent_cdm_1917118/parent_cdm.json'),
              'z39': read('fields.json')}
    census = read('../g451_pair_update_1923299/measurements.json')
    for m in 'lq':
        own = census['centre_rings'][m]['profiles']['tag']
        assert tables['z39']['peak_positions_box'][m] == own['xyz_box']
        row = next(r for r in own['rings'] if r['r_kpc'] == 8)
        for mesh in tables['z39']['meshes'].values():
            ring = next(r for r in mesh['frames'][m] if r['radius_proper_kpc'] == 8)
            assert math.isclose(row['inward_m_s2'],ring['native_m_s2'],rel_tol=1.e-10)
    for name, table in tables.items():
        assert table['azimuths'] == 64 and not table['active_stars']
        assert table['step'] == (621 if name == 'step621' else 779)
        expected = {(m, r) for m in 'lq' for r in (8,12,16)}
        for item in output[name]:
            m, r = item['frame'], item['radius_proper_kpc']
            expected.remove((m, r))
            for tag, n in [('coarse', '256'), ('fine', '512')]:
                mesh = table['meshes'][n]
                row, = [x for x in mesh['frames'][m] if x['radius_proper_kpc'] == r]
                assert row['native_amr_resolved'] and r >= 2 * mesh['cell_proper_kpc']
                data = row['inward_median_m_s2']
                a = data['newtonian_gas_and_cdm']
                b = data['newtonian_lcdm_gas']
                c = data['qumond_lcdm_gas']
                d = data['newtonian_qumond_gas']
                e = data['qumond_qumond_gas']
                # Order 1 takes A -> B -> C -> E. Order 2 takes A -> B -> D -> E.
                paths = [[b-a, c-b, e-c], [b-a, e-d, d-b]]
                avg = item[tag]['terms']
                for key, x, y in zip(('remove_cdm','change_law','change_gas'), *paths):
                    assert math.isclose(avg[key],(x+y)/2,abs_tol=1.e-26,rel_tol=1.e-12)
                    assert math.isclose(item['changes'][key],
                                        item['fine']['terms'][key]-item['coarse']['terms'][key],
                                        abs_tol=1.e-26,rel_tol=1.e-12)
                assert math.isclose(sum(avg.values()),e-a,abs_tol=1.e-26,rel_tol=1.e-12)
                assert math.isclose(item[tag]['interaction'],(e-c)-(d-b),abs_tol=1.e-26,rel_tol=1.e-12)
                yield [name,m,r,n,a,b,c,d,e,avg['remove_cdm'],avg['change_law'],avg['change_gas'],e-a]
        assert not expected


if __name__ == '__main__':
    rows = list(verify())
    assert len(rows) == 24
    for name,m,r,n,a,b,c,d,e,*rest in rows:
        if m == 'l':
            assert a > c > b > 0 and e < d < 0
        else:
            assert a < c < b < 0 and e < d < 0
        if r == 8 and m == 'l':
            print(name,n,'C/A',c/a,'C-B',c-b,'E-D',e-d)
    with open("rings.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow('epoch peak R_kpc mesh N_total N_L Q_L N_Q Q_Q remove_CDM change_law change_gas gap'.split())
        w.writerows(rows)
    for row in rows:
        print(*row[:4],*(f"{x*1.e12:+.4f}" for x in row[4:]))
