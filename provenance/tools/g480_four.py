"""Compare Group 480 thermal histories without extrapolating a continuum value."""
import csv
import math
from pathlib import Path
import sys

from g480_budget import budget, differences
from g480_moments import compare, take
from g480_temp import table


def tracks(paths):
    grids = []
    for path, n in zip(paths,(16,32),strict=True):
        with (path/'zoom/region.csv').open() as f:
            records = list(csv.DictReader(f))
        assert len(records)==3*n
        grids.append({(int(r['step']),r['region']):r for r in records})
    for i in range(16):
        for region in ('box','marked','outside'):
            a,b = grids[0][i,region],grids[1][2*i+1,region]
            assert abs(float(a['a'])/float(b['a'])-1)<2e-5
            for key in ('T2_K','std_T2_K','clumping','mass_fraction'):
                x,y = float(a[key]),float(b[key])
                assert min(x,y)>0 and math.isfinite(x+y)
                yield [i+1,region,a['a'],b['a'],key,x,y,y-x,y/x-1]


def main(paths):
    assert len(paths)==4
    samples = [take(p,w) for p,w in zip(paths,(1,2,4,8))]
    rows = list(compare(samples[:3]))
    table('control.csv','epoch region a_base a_half a_quarter quantity base half quarter '
          'delta1 delta2 fractional1 fractional2 shrinking reversal',rows)
    new = list(compare(samples[1:]))
    table('comparison.csv','epoch region a_half a_quarter a_eighth quantity half quarter eighth '
          'delta1 delta2 fractional1 fractional2 shrinking reversal',new)
    data = list(tracks(paths[2:]))
    assert len(data)==192 and len(rows)==len(new)==52
    table('tracks.csv','epoch region a_quarter a_eighth quantity quarter eighth delta fractional',data)
    by_key = {(r[0],r[1],r[4]):r for r in data}
    for row in new:
        if row[5]!='all_tracer_T2_K':
            assert row[7:9]==by_key[4*row[0],row[1],row[5]][5:7]
    accounts = [list(budget(p/'zoom',w*4,w)) for p,w in zip(paths,(1,2,4,8))]
    for group,sample in zip(accounts,samples,strict=True):
        for row in group:
            assert math.isclose(row[3],sample[row[0],'box']['T2_K'],rel_tol=2e-6)
    table('offsets.csv','epoch from_div to_div dT2_K dpressure_L8_K dpressure_fine_K dthermal_K dremainder_K dterminal_pressure_K signed_ratio',
          [r for left,right in zip(accounts,accounts[1:]) for r in differences(left,right)])


if __name__=='__main__':
    assert __debug__
    main([Path(x) for x in sys.argv[1:]])
