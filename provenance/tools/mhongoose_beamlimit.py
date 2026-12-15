"""Geometry-only beam ceilings conditional on the original r15 footprint."""
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from ngc1744_histories import read,save


def main(src,out):
    out.mkdir()
    meta = read(Path(__file__).resolve().parents[1]/'results/mhongoose_centres/geometry.csv')
    rings = read(src/'rings.csv')
    rows = []
    for r in read(src/'summary.csv'):
        key = r['id']
        info, = [v for v in meta if v['id']==key]
        ci = np.cos(np.deg2rad(float(info['inclination_deg'])))
        both = []
        for tag in ('survey','centre'):
            selected = [v for v in rings if v['id']==key and v['origin']==tag]
            assert [int(x['r_arcsec']) for x in selected]==list(range(8,249,16))
            both.append({int(x['r_arcsec']) for x in selected if int(x['pairs'])==11})
        common = set.intersection(*both)
        assert len(common)==int(r['common_rings'])
        triples = [(a,b,c) for a,b,c in combinations(sorted(common),3) if b-a==c-b]
        for inner in (0,1):
            # Stronger condition makes the first radius at least one spacing from zero.
            valid = [(a,b,c) for a,b,c in triples if a>=inner*(b-a)]
            steps = [b-a for a,b,c in valid]
            if inner==0:
                assert steps.count(int(r['step']))==int(r['triplets'])
            rows.append(dict(id=key,galaxy=r['galaxy'],inner_spacing=inner,
                             max_step=max(steps,default=0),max_beam=max(steps,default=0)*ci,
                             beam_for_32=32*ci,count32=steps.count(32),
                             middles=' '.join(str(b) for a,b,c in valid if b-a==32)))
    save(out/'limits.csv',rows)
    print((out/'limits.csv').read_text(),end='')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
