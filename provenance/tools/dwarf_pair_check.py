"""Check both members of a material link without a second photometric cut."""
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import diags

from dwarf_overlap import matches
from dwarf_trace_all import screen, unique_groups
from lcdm_z0_center_sensitivity import periodic_delta
from rar_dwarf_rank import read, write


SIDES = ('coarse', 'fine')
METRICS = ('m200c', 'bracketed', 'max_offset', 'max_change', 'neighbor_r200',
           'passes', 'all_above_500')


def indexed(path):
    rows = read(path)
    result = {int(r['group_id']): r for r in rows}
    assert len(rows) == len(result)
    return result


def collect(tables, profiles, ranks, floor, factor):
    """Keep all source outcomes, but count reciprocal pairs only once."""
    coverage, pairs = [], {}
    for i, table in enumerate(tables):
        assert set(table) == set(ranks[i])
        for g, r in sorted(table.items()):
            h = int(r['match']) if r['match'] != '' else None
            n, total, other = map(int, (r['shared'], r['total'], r['other_total']))
            assert total == int(profiles[i][g]['hop_particles']) * (1 if i else factor)
            assert 0 <= n <= min(total, other)
            assert float(r['m200c']) == float(profiles[i][g]['m200c_msun'])
            assert (r['also_ranked'] == 'True') == (h in ranks[1-i])
            linked = r['mutual'] == 'True' and 2*n > max(total, other)
            assert (r['material_link'] == 'True') == linked
            status = r['status']
            if status == 'check_both_centers':
                assert linked
                key = (h, g) if i else (g, h)
                counts = (other, total) if i else (total, other)
                for side, group in enumerate(key):
                    p = profiles[side][group]
                    assert p['status'] == 'measured_but_provisional'
                    assert min(float(p['n200c_equiv']), int(p['hop_particles'])) >= 500
                    assert int(p['hop_particles']) * (1 if side else factor) == counts[side]
                # The input status applies the coarse mass limit only to the source.
                if float(profiles[1][key[1]]['m200c_msun']) < floor:
                    status = 'below_coarse_mass_floor'
                else:
                    assert float(profiles[0][key[0]]['m200c_msun']) >= floor
                    saved = pairs.setdefault(key, (n, *counts))
                    assert saved == (n, *counts)
                    if h in ranks[1-i]:
                        back = tables[1-i][h]
                        assert int(back['match']) == g and back['status'] == 'check_both_centers'
            coverage.append(dict(side=SIDES[i], group_id=g, partner=h, material_link=linked,
                                 input_status=r['status'], status=status,
                                 ranks=json.dumps(ranks[i][g], sort_keys=True)))
    for i in (0, 1):
        assert len({k[i] for k in pairs}) == len(pairs)
    return coverage, pairs


def complete(cat, trace, snap, n, meta, profiles, ranks, wanted, replay):
    old = indexed(trace/'products/groups.csv')
    assert set(old) == set(unique_groups(read(cat/'products/shortlist.csv')))
    result = {g: old[g] for g in wanted if g in ranks}
    missing = {g: {} for g in sorted(wanted - result.keys())}
    extra = {}
    if replay:
        reference = {r['group_id']: r['centers'] for r in
                     json.loads((trace/'products/centers.json').read_text())}
    for record, centers, *_ in screen(n, snap, cat, meta, profiles, missing):
        g = record['group_id']
        result[g] = {k: '' if v is None else str(v) for k, v in record.items()}
        extra[g] = centers
        if replay:
            assert centers == reference[g]
            assert all(result[g][k] == old[g][k] for k in METRICS)
    assert set(result) == wanted
    for g, r in result.items():
        assert float(r['m200c']) == float(profiles[g]['m200c_msun'])
    return result, extra


def pair_rows(pairs, profiles, ranks, measured, box):
    for (g, h), (shared, left, right) in sorted(pairs.items()):
        a, b = profiles[0][g], profiles[1][h]
        centers = [np.array([float(p['center_'+k+'_box']) for k in 'xyz']) for p in (a, b)]
        distance = np.linalg.norm(periodic_delta(*centers))*box
        row = dict(coarse=g, fine=h, shared=shared, coarse_fraction=shared/left,
                   fine_fraction=shared/right, fine_over_coarse=float(b['m200c_msun'])/float(a['m200c_msun']),
                   separation_coarse_r200=distance/float(a['r200c_mpc']))
        for i, group in enumerate((g, h)):
            prefix = SIDES[i] + '_'
            row[prefix+'ranked'] = group in ranks[i]
            row.update({prefix+k: measured[i][group][k] for k in METRICS})
        row['both_pass'] = all(row[s+'_passes'] == 'True' for s in SIDES)
        row['both_above_500'] = all(row[s+'_all_above_500'] == 'True' for s in SIDES)
        yield row


def regression(profiles, ranks, floor):
    # Identity links on the real 256 catalogue, with one-sided and repeated selections.
    counts = np.zeros(max(profiles[0])+2, dtype=np.int64)
    for g in ranks[0]:
        counts[g] = int(profiles[0][g]['hop_particles'])
    joint = diags(counts, format='csr')
    keys = sorted(ranks[0])
    assert len(keys) == 12
    selected = [{g: ranks[0][g] for g in subset} for subset in (keys[:8], keys[4:])]
    tables = []
    for i in (0, 1):
        rows = matches(joint, selected[i], selected[1-i], *profiles, floor)
        tables.append({r['group_id']: {k: str(v) for k, v in r.items()} for r in rows})
    g = keys[0]
    source = [{g: tables[0][g]}, {}]
    single = [{g: selected[0][g]}, {}]
    fine = {g: dict(profiles[1][g], m200c_msun=floor*.99, n200c_equiv=3960)}
    outcome, pairs = collect(source, [profiles[0], fine], single, floor, 1)
    assert not pairs and outcome[0]['status'] == 'below_coarse_mass_floor'
    for name, updates in (
            ('unassigned', dict(match='', shared=0, other_total=0, mutual='False')),
            ('ambiguous_membership', dict(shared=counts[g]//2, other_total=2*(counts[g]//2)))):
        row = dict(source[0][g], status=name, material_link='False', **updates)
        outcome, pairs = collect([{g: row}, {}], profiles, single, floor, 1)
        assert not pairs and outcome[0]['status'] == name
    print('Synthetic identity links on 256 only. Fine mass floor, unassigned and half-share controls passed.')
    return tables, selected


def main(mode, base, out, *fine_paths):
    replay = mode == 'replay'
    assert replay or mode == 'cross'
    analysis = base/'analysis'
    cats = [analysis/'dwarf_catalog_1756883']
    traces = [analysis/'dwarf_trace_all_1756982']
    snaps = [base/'runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5']
    grids = [256]
    if replay:
        assert not fine_paths
        for items in (cats, traces, snaps, grids):
            items.append(items[0])
    else:
        cat, trace, snap, link_dir = fine_paths
        cats.append(cat)
        traces.append(trace)
        snaps.append(snap)
        grids.append(512)
    meta = [json.loads((c/'products/summary.json').read_text()) for c in cats]
    for m, n, snap in zip(meta, grids, snaps, strict=True):
        assert m['particle_count'] == n**3 and Path(m['snapshot']) == snap
        assert abs(m['aexp']-1) < 1.e-8
    factor = 1 if replay else 8
    floor = 500*meta[0]['particle_mass_msun']
    np.testing.assert_allclose(meta[0]['particle_mass_msun'], factor*meta[1]['particle_mass_msun'], rtol=1e-8)
    boxes = [m['box_mpc_h']/m['h'] for m in meta]
    np.testing.assert_allclose(*boxes, rtol=1e-8)
    profiles = [indexed(c/'products/candidate_m200c.csv') for c in cats]
    ranks = [unique_groups(read(c/'products/shortlist.csv')) for c in cats]
    if replay:
        tables, ranks = regression(profiles, ranks, floor)
    else:
        links = link_dir/'products'
        tables = [indexed(links/(s+'.csv')) for s in SIDES]
    coverage, pairs = collect(tables, profiles, ranks, floor, factor)
    measured, extra = [], {}
    for i, side in enumerate(SIDES):
        wanted = {key[i] for key in pairs}
        data, extra[side] = complete(cats[i], traces[i], snaps[i], grids[i], meta[i],
                                     profiles[i], ranks[i], wanted, replay)
        measured.append(data)
        print(side, 'source outcomes', dict(Counter(r['status'] for r in coverage if r['side']==side)),
              'additional groups measured', len(extra[side]))
    rows = list(pair_rows(pairs, profiles, ranks, measured, boxes[0]))
    passed = [r for r in rows if r['both_pass']]
    print('coarse mass limit in solar masses', floor)
    print('distinct pairs, both pass, also above 500 at all centres',
          len(rows), len(passed), sum(r['both_above_500'] for r in passed))
    if replay:
        assert len(coverage) == 16 and len(rows) == 12 and all(len(v) == 4 for v in extra.values())
        assert {r['coarse'] for r in passed} == {973, 1059}
        assert [r['coarse'] for r in passed if r['both_above_500']] == [1059]
        assert all(r['separation_coarse_r200']==0 and r['fine_over_coarse']==1 for r in rows)
        print('Reproduced 40 withheld centre profiles and 8 neighbour checks. No 512 data used.')
    fields = ['coarse', 'fine', 'shared', 'coarse_fraction', 'fine_fraction',
              'fine_over_coarse', 'separation_coarse_r200']
    fields += [s+'_'+k for s in SIDES for k in ('ranked', *METRICS)]
    write(out/'pairs.csv', rows, fields+['both_pass', 'both_above_500'])
    write(out/'coverage.csv', coverage)
    (out/'additional_centers.json').write_text(json.dumps(extra, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main(sys.argv[1], *map(Path, sys.argv[2:]))
