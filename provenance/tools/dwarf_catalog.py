"""Audit periodic dwarf selection against the historical catalogues or the new IDs."""
import json
import sys
from pathlib import Path
from rar_dwarf_rank import read, rank
from lcdm_z0_candidate_lagrangian_trace import shared_anchor_reference

root = Path(__file__).resolve().parents[1]/'results'
out = Path('products')
n = int(sys.argv[1])
meta = json.loads((out/'summary.json').read_text())
assert meta['particle_count']==n**3
assert json.loads(Path('catalog_summary.json').read_text())['input_particles']==n**3
rank(root,out,include_47=True)
ranges = read(out/'ranges.csv')
assert len(ranges)==28
short = read(out/'shortlist.csv')
cat = {int(r['group_id']):r for r in read(out/'candidate_m200c.csv')}
for target in sorted({r['galaxy'] for r in short}):
    ref, ids = shared_anchor_reference(out/'shortlist.csv',target,meta['parent_h0_km_s_mpc'])
    assert 3<=len(ids)<=12
    assert all(cat[g]['n200c_500_particle_flag']=='True' for g in ids)
if n==256:
    old = root/'dwarf_so_1755149/products'
    assert (old/'candidate_m200c.csv').read_bytes()==(out/'candidate_m200c.csv').read_bytes()
    assert [r for r in ranges if not r['target'].startswith('DDO47_')]==read(old/'ranges.csv')
    assert [r for r in read(out/'overlap.csv') if r['galaxy']!='DDO47']==read(old/'overlap.csv')
    earlier = root/'ddo47_parent_1756650/products'
    assert short==read(earlier/'shortlist.csv')
    for row in read(earlier/'summary.csv'):
        for floor in ('100','500'):
            test, = [r for r in ranges if r['target']=='DDO47_ml'+row['ml'] and r['floor']==floor]
            assert test['count']==row['n'+floor]
    print('Verified historical masses, intervals, overlaps and DDO 47 shortlist')
else:
    assert n==512 and meta['id_source_sha256']=='d20c57735d36ddffd592c9de73692327046e21dfb9588b44d5773b84c5d8cba2'
print('ranked rows',len(short),'unique groups',len(set(r['group_id'] for r in short)))
