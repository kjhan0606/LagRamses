"""Compare a post-initialization buffer control against the archived G480 reader."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

from g480_reader import analyze


def meshes(log):
    rows = {}
    for level in range(8,12):
        before, after = map(int,re.findall(rf'Level\s+{level} has\s+(\d+) grids',log))
        assert before>0 and after>0
        rows[level] = dict(initial=before, final=after, added=after-before,
                           growth_percent=100*(after-before)/before)
    return rows


def adaptive_namelist(original):
    control = original.replace('Fixed refinement map.', 'Adaptive particle-count refinement.')
    control = control.replace('ic_refmap_fixed=.true.', 'ic_refmap_fixed=.false.')
    return control.replace('m_refine=100*-1.', 'm_refine=100*8.\n  mass_cut_refine=2.3283064365386963d-10')


def main(adaptive):
    ref = Path('provenance/results/g480_reader_1758575')
    old = gzip.decompress((ref/'run.log.gz').read_bytes())
    assert hashlib.sha256(old).hexdigest()+'  run.log' in (ref/'artifacts.sha256').read_text().splitlines()
    config = (ref/'effective.nml').read_text()
    assert Path('effective.nml').read_text()==(adaptive_namelist(config) if adaptive else config)
    assert (ref/'target.xyz').read_bytes()==Path('target.xyz').read_bytes()
    baseline = old.decode()
    control = Path('run.log').read_text()
    first, second = analyze(baseline),analyze(control,adaptive)
    for key in ('initial_counts','particle_signature','code_mass','traced_sites','missing','duplicate'):
        assert first[key]==second[key], key
    high, low = meshes(baseline),meshes(control)
    assert all(high[i]['initial']==low[i]['initial'] for i in high)
    assert high[11]['added']==272783
    data = dict(adaptive=adaptive,baseline=high,control=low,initial_signature=first['particle_signature'],
                same_counts=all(r['added']==0 for r in low.values()),
                control_max_mg_error=second['max_mg_error'])
    for name,log in [('baseline',baseline),('control',control)]:
        times = re.findall(r'Fine step=\s*(\d+).*?\sa=\s*([0-9.E+-]+)',log)
        assert [int(s) for s,_ in times]==list(range(5))
        data[name+'_aexp'] = [float(v) for _,v in times]
    if adaptive:
        rows = re.findall(r'source=density level=(\d+) step=(\d+) active=(\d+) flagged=(\d+) m_refine=\s*(\S+)',control)
        assert {int(r[0]) for r in rows}>={8,9,10}
        assert all(float(r[4])==8 and int(r[3])<=int(r[2]) for r in rows)
        data['rank_one_density_flags'] = rows
    Path('mesh.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    if '--prepare' in sys.argv:
        path = Path('effective.nml')
        path.write_text(adaptive_namelist(path.read_text()))
    else:
        main('--adaptive' in sys.argv)
