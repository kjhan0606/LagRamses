"""Compare mass-weighted thermal moments at common expansion epochs."""
from pathlib import Path
import csv
import math
import sys

from g480_temp import table


def take(path, width):
    with (Path(path)/'zoom/region.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 12*width
    values = {}
    for j,row in enumerate(rows):
        assert int(row['step']) == j//3 and row['region'] == ('outside','marked','box')[j%3]
        if (j//3+1)%width:
            continue
        data = {k:float(v) for k,v in row.items() if k!='region'}
        assert all(map(math.isfinite,data.values()))
        values[(j//3+1)//width,row['region']] = data
    return values


def compare(samples):
    b,h,q = samples
    assert b.keys() == h.keys() == q.keys() and len(b) == 12
    for key in b:
        a = [s[key]['a'] for s in samples]
        assert max(abs(x/a[0]-1) for x in a) < 2e-5
        quantities = ['T2_K','std_T2_K','clumping','mass_fraction']
        if key[1]=='box':
            quantities.append('all_tracer_T2_K')
        for field in quantities:
            x,y,z = (s[key][field] for s in samples)
            assert min(x,y,z)>0
            d1,d2 = y-x,z-y
            yield [*key,*a,field,x,y,z,d1,d2,y/x-1,z/y-1,
                   int(abs(d2)<abs(d1)),int(d1*d2<0)]


if __name__ == '__main__':
    assert __debug__ and len(sys.argv)==4
    samples = [take(path,w) for path,w in zip(sys.argv[1:],(1,2,4))]
    table('comparison.csv','epoch region a_base a_half a_quarter quantity base half quarter '
          'delta1 delta2 fractional1 fractional2 shrinking reversal',compare(samples))
