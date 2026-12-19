"""Compare fixed sites and remove the surrounding gas contrast at each epoch."""
import csv
import json
import math
from pathlib import Path

from peak_reference_aperture_evolution import main


def table(path):
    with open(path) as stream:
        result = {(r['site'], r['model'], int(r['radius_cells'])): r for r in csv.DictReader(stream)}
    assert len(result) == 48
    return result


def pair(inner, outer, key):
    ni, no = int(inner['count']), int(outer['count'])
    assert (ni, no) == (33, 257)
    return no*(float(inner[key])-float(outer[key]))/(no-ni)


mode = Path('mode.txt').read_text().strip()
epoch = {'late': .10003091600664463, 'replay': .02000715729523397}[mode]
main(epoch)
before = table('earlier.csv')
now = table('apertures.csv')
assert set(before) == set(now)
for k, row in before.items():
    for key in ['initial_delta', 'mass_z99_msun', 'initial_moving_rate_per_myr']:
        assert math.isclose(float(row[key]), float(now[k][key]), rel_tol=1.e-11)
    if mode == 'replay':
        assert row == now[k]
result = []
for site, model, radius in sorted(before):
    if radius != 2:
        continue
    i, j = (site, model, 2), (site, model, 4)
    excess = [pair(src[i], src[j], field) for src, field in
              [(before, 'initial_delta'), (before, 'final_delta'), (now, 'final_delta')]]
    change = float(now[i]['mass_end_msun']) - float(before[i]['mass_end_msun'])
    assert math.isclose(change, float(now[i]['mass_change_msun']) - float(before[i]['mass_change_msun']),
                        abs_tol=1.e-3, rel_tol=1.e-10)
    result.append(dict(site=site, model=model, excess_z99=excess[0], excess_z49=excess[1],
                       excess_final=excess[2], excess_change_since_z49=excess[2]-excess[1],
                       mass_change_since_z49_msun=change))
assert len(result) == 12
assert {r["site"] for r in result} >= {"l_PP", "q_PP"}
Path('growth.json').write_text(json.dumps(dict(mode=mode, final_a=epoch, rows=result),
                                          indent=2, allow_nan=False)+'\n')
