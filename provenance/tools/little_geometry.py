"""Geometry-only feasibility on every non-SPARC principal LITTLE THINGS table."""
import csv
import json
import sys
from itertools import combinations
from math import cos, radians
from pathlib import Path
from zipfile import ZipFile

# Iorio et al. 2017, Tables 1 and 2. Sky major beam and inclination spread.
beam = {'CVn I dwA':(10.9,10.9),'DDO 47':(16.1,1.7),'DDO 52':(11.8,2.9),
        'DDO 53':(6.3,2.),'DDO 101':(8.3,1.7),'DDO 133':(12.4,3.7),
        'DDO 210':(16.6,3.2),'DDO 216':(16.2,5.),'NGC 1569':(15.,5.6),
        'UGC 8508':(15.,5.3)}
archive,summary,out = map(Path,sys.argv[1:])
out.mkdir()
s = json.loads(summary.read_text())['little_things']
targets = {d['galaxy']:d['iorio'] for d in s['galaxies'] if 'iorio' in d and not d['within_two_arcmin']}
assert targets.keys()==beam.keys()
result = []
with ZipFile(archive) as files:
    for name,meta in targets.items():
        with files.open(meta['table']) as source:
            # Discard all columns after the two radii without parsing them.
            rings = [tuple(map(float,line.split(None,2)[:2])) for line in source
                     if line.strip() and not line.lstrip().startswith(b'#')]
        assert len(rings)==meta['n_rings']
        assert all(a<c and b<d for (a,b),(c,d) in zip(rings,rings[1:]))
        assert (rings[0][1],rings[-1][1])==(meta['min_radius_kpc'],meta['max_radius_kpc'])
        b,di = beam[name]
        inc = meta['inclination_deg']
        keep = [a for a,r in rings if r>=1 and (name!='DDO 47' or a>=120)]
        for tilt,i in [('low',inc-di),('mean',inc),('high',inc+di)]:
            limits = [(min(m-a,c-m)*cos(radians(i))/2,(a,m,c)) for a,m,c in combinations(keep,3)]
            best = max([x for x,t in limits],default=0.)
            accepted = [t for x,t in limits if x>=b]
            assert len(accepted)==sum(min(m-a,c-m)>=2*b/cos(radians(i)) for a,m,c in combinations(keep,3))
            if name=='DDO 47' and tilt=='mean':
                assert accepted==[(120.,165.,210.)]
            rec = dict(galaxy=name,tilt=tilt,inc=i,beam=b,eligible=len(keep),triplets=len(accepted),
                       beam_ceiling=best if limits else '',native_possible=int(bool(limits)),
                       optimal='|'.join('/'.join(f'{v:g}' for v in t) for x,t in limits if x==best))
            result.append(rec)
            if tilt=='mean':
                print(name,len(keep),len(accepted),round(best,3),b)
for j in range(0,30,3):
    low,nom,high = result[j:j+3]
    assert low['triplets']>=nom['triplets']>=high['triplets']
with (out/'geometry.csv').open('x') as f:
    writer = csv.DictWriter(f,fieldnames=result[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(result)
