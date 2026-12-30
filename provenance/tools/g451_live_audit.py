"""Verify native MPI restart counts and summarize the measured field residuals."""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_live_header import counts


def worst(grid, prefix):
    measures = [(v['scaled'], k, level, v['absolute'])
                for k, levels in grid.items() if k.startswith(prefix)
                for level, v in levels.items()]
    scaled, field, level, absolute = max(measures)
    return dict(field=field, level=level, scaled=scaled, absolute=absolute)


def test(root, label):
    result = json.loads((root / 'comparison.json').read_text())
    q = result['model'] == 'q'
    out = {arm: counts(root / arm / 'output_00002') for arm in ('reference', 'doubled')}
    ref, changed = out.values()
    assert [ref['ranks'], changed['ranks']] == result['ranks']
    assert ref['hdf5'] == changed['hdf5']
    assert ref['step'] == changed['step'] == result['end']
    assert ref['match'] == changed['match'] == (label != 'l_old')
    p = result['particles']
    for arm in out:
        h = out[arm]['hdf5']
        assert h['dm'] == p['cdm']['count'] and h['clouds'] == p['clouds']['count']
        assert h['stars'] == result[arm]['end_stars']
        assert result[arm]['births'] == p['new_stars']['count']
        assert result[arm]['start_stars'] == p['saved_stars']['count']
        if label == 'l_old':
            assert out[arm]['header']['dm'] == 0 and out[arm]['header']['clouds'] == h['dm'] + h['clouds']
    assert all(p[k].get('changed_ids', 0) == 0 for k in ('saved_stars', 'cdm', 'clouds'))
    assert result['tick_changes'] == 0
    assert result['reference']['primordial_updates'] == result['doubled']['primordial_updates']
    for k in ('new_stars', 'clouds'):
        if p[k]['count']:
            assert p[k]['position_max'] < p[k]['next_neighbour_min']
    return dict(outputs=out, gas=worst(result['grid'], 'uold_'),
                density=worst({k:v for k,v in result['grid'].items() if k == 'uold_1'}, 'uold_1'),
                acceleration=worst(result['grid'], 'f_'), potential=worst(result['grid'], 'phi'),
                delta_a=result['header']['aexp']['absolute'],
                delta_dt=result['header']['dtold']['absolute'],
                new_ids_changed=p['new_stars']['changed_ids'], new_star_position_offset=p['new_stars']['position_max'],
                next_distance=p['new_stars']['next_neighbour_min'],
                ticks_changed=result['tick_changes'], returned=result['individual_returns']['scaled'],
                energy=result['individual_energies']['scaled'],
                bh_mass=None if q else result['sinks']['msink']['scaled'])


if __name__ == "__main__":
    assert len(sys.argv) == 5 and not sys.flags.optimize
    root, q, before, after = map(Path, sys.argv[1:])
    prod = counts(root / 'output_00003')
    assert prod['step'] == 572 and prod['ranks'] == 8
    assert prod['hdf5'] == dict(total=51043042, dm=51043042, stars=0, sinks=0, clouds=0)
    assert prod['header']['dm'] == 0 and prod['header']['clouds'] == 51043042
    audit = dict(production_original=prod, q=test(q, 'q'), l_old=test(before, 'l_old'),
                 l_fixed=test(after, 'l_fixed'))
    audit['same_lcdm_comparison'] = (before / 'comparison.json').read_bytes() == (after / 'comparison.json').read_bytes()
    print(json.dumps(audit, indent=2, allow_nan=False))
