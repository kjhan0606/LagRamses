"""Compare a post-initialization buffer control against the archived G480 reader."""
import gzip
import hashlib
import json
from pathlib import Path
import re

from g480_reader import analyze


def meshes(log):
    rows = {}
    for level in range(8,12):
        before, after = map(int,re.findall(rf'Level\s+{level} has\s+(\d+) grids',log))
        assert before>0 and after>0
        rows[level] = dict(initial=before, final=after, added=after-before,
                           growth_percent=100*(after-before)/before)
    return rows


def main():
    ref = Path('provenance/results/g480_reader_1758575')
    old = gzip.decompress((ref/'run.log.gz').read_bytes())
    assert hashlib.sha256(old).hexdigest()+'  run.log' in (ref/'artifacts.sha256').read_text().splitlines()
    for name in ('effective.nml','target.xyz'):
        assert (ref/name).read_bytes()==Path(name).read_bytes()
    baseline = old.decode()
    control = Path('run.log').read_text()
    first, second = map(analyze,(baseline,control))
    for key in ('initial_counts','particle_signature','code_mass','traced_sites','missing','duplicate'):
        assert first[key]==second[key], key
    high, low = meshes(baseline),meshes(control)
    assert all(high[i]['initial']==low[i]['initial'] for i in high)
    assert high[11]['added']==272783
    data = dict(baseline=high,control=low,initial_signature=first['particle_signature'],
                same_counts=all(r['added']==0 for r in low.values()),
                control_max_mg_error=second['max_mg_error'])
    for name,log in [('baseline',baseline),('control',control)]:
        times = re.findall(r'Fine step=\s*(\d+).*?\sa=\s*([0-9.E+-]+)',log)
        assert [int(s) for s,_ in times]==list(range(5))
        data[name+'_aexp'] = [float(v) for _,v in times]
    Path('mesh.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
