"""Compare displaced and padded AMR solutions against a common periodic FFT baseline."""
import csv
from itertools import product
from math import isfinite

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

def identity(a):
    return a['map'],float(a['stellar']),float(a['concentration'])

source = read('native_pairs')
stats = []
for n in (256,512):
    edges = read(f'gaps{n}')
    for family in ('nfw','dc14'):
        refs = {}
        cases = {}
        for a in source:
            if a['control']!=family or int(a['mesh'])!=n:
                continue
            k = identity(a)
            ref = float(a['full'])
            assert ref<0 and refs.setdefault(k,ref)==ref
            cases.setdefault('R'+a['R']+'Z'+a['Z'],{})[k] = float(a['native'])
        assert len(refs)==18
        for a in edges:
            if a['family']!=family or a['sampler']!='centres':
                continue
            k = identity(a)
            gap = float(a['gap'])
            assert abs(gap-float(a['shift'])-cases['R6Z1'][k])<1e-8
            if float(a['edge_kpc'])<6:
                cases.setdefault(a['axis']+a['edge_kpc'],{})[k] = gap
        assert len(cases)==8
        for name,values in cases.items():
            assert values.keys()==refs.keys() and all(isfinite(x) for x in values.values())
            delta = [abs(values[k]-v) for k,v in refs.items()]
            rel = [abs(values[k]/v-1) for k,v in refs.items()]
            stats.append([n,family,name,min(delta),max(delta),max(rel),
                          sum(abs(values[k]-v)<abs(cases['R6Z1'][k]-v) for k,v in refs.items())])
with open('padding.csv','x') as out:
    writer = csv.writer(out)
    writer.writerow('mesh family geometry min_absolute_dex max_absolute_dex max_fraction closer_than_R6Z1'.split())
    writer.writerows(stats)
