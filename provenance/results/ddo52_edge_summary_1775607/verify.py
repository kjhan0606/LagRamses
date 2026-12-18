"""Validate the fixed ring contrast and summarize signed model differences."""
import csv
from itertools import product
from math import log10

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def key(row):
    return row['map'],row['axis'],float(row['edge_kpc']),row['sampler']

columns = 'mesh sampler halo min_gap max_gap max_abs_shift max_fraction_shift separated_by max_speed_shift max_ray_change min_ray_count_outward max_ray_count_outward'.split()
w = log10(2)/log10(3)
summary = []
pairs = {}
for n in (256,512):
    profiles = read(f'profiles{n}.csv')
    gaps = read(f'gaps{n}.csv')
    assert len(profiles)==120 and len(gaps)==360
    speeds = {(*key(a),a['field'],int(a['arcsec'])):float(a['speed_kms']) for a in profiles}
    assert len(speeds)==120
    for a in gaps:
        r = [36,72,108]
        g = [log10(speeds[(*key(a),'QUMOND',x)]**2/x) for x in r]
        q = (w-1)*g[0]+g[1]-w*g[2]
        assert abs(q-float(a['qumond']))<1e-11
        assert abs(q-float(a['halo'])-float(a['gap']))<1e-11
        k = (n,*key(a),a['family'],a['stellar'],a['concentration'])
        assert k not in pairs
        pairs[k] = float(a['gap'])
    for sampler,h in product(('centres','replicated'),('nfw','dc14')):
        rows = [a for a in gaps if a['sampler']==sampler and a['family']==h and float(a['edge_kpc'])<6]
        p = [a for a in profiles if a['sampler']==sampler and a['field']=='QUMOND' and float(a['edge_kpc'])<6]
        assert len(rows)==72 and len(p)==24
        diff = [float(a['gap']) for a in rows]
        shift = [float(a['shift']) for a in rows]
        sep = min(float(a['halo']) for a in rows)-max(float(a['qumond']) for a in rows)
        out = [int(a['outward']) for a in p]
        summary.append([n,sampler,h,min(diff),max(diff),max(map(abs,shift)),
                        max(abs(s/(d-s)) for d,s in zip(diff,shift)),sep,
                        max(abs(float(a['speed_shift'])) for a in p),
                        max(float(a['max_ray_delta_over_median']) for a in p),min(out),max(out)])
with open('summary.csv','x') as f:
    writer = csv.writer(f)
    writer.writerow(columns)
    writer.writerows(summary)
with open('changes.csv','x') as f:
    writer = csv.writer(f)
    writer.writerow(['family','edge_kpc','max_grid_change_centres','max_sampler_change_256','max_sampler_change_512'])
    for h,d in product(('nfw','dc14'),(3.5,5.)):
        settings = [(m,a,s,c) for n,m,a,e,t,b,s,c in pairs if n==256 and t=='centres' and b==h and e==d]
        assert len(settings)==36
        def change(n1,n2,t):
            return max(abs(pairs[n1,m,a,d,'centres',h,s,c]-pairs[n2,m,a,d,t,h,s,c]) for m,a,s,c in settings)
        writer.writerow([h,d,change(256,512,'centres'),change(256,256,'replicated'),change(512,512,'replicated')])
