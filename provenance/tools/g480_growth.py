"""Continue the validated AMR configuration from identical ICs to 64 coarse steps."""
import json
from pathlib import Path
import sys
from g480_deep import config, census, run, prepare, REF


def regression():
    initial = {int(k):v for k,v in json.loads((REF/'reader.json').read_text())['initial_counts'].items()}
    lines = []
    for k in range(1,65):
        for level in range(8,18):
            bins = [initial.get(level,0) if j==level else 0 for j in range(8,13)]
            if level==11:
                bins[3]-=k
            if level==17:
                bins[3]=k
            lines.append(f'G480_CENSUS {k} {level} {.02+.0005*k} '+ ' '.join(map(str,bins))+' 0')
    history = census('\n'.join(lines),initial,64)
    assert all(row['above_ic']==k and row['top_occupied']==17 and row['coarse_above_ic']==0
               for k,row in history.items())
    for bad in (lines[:-1],lines+lines[-1:],lines[:-1]+[lines[-1].replace(' 64 0 0',' 63 0 0')],
                lines[:-1]+[lines[-1][:-1]+'1']):
        try:
            census('\n'.join(bad),initial,64)
        except AssertionError:
            continue
        raise AssertionError('Corrupt mass census accepted')


if __name__=='__main__':
    regression()
    prior = Path(sys.argv[-1])
    assert (prior/'effective.nml').read_text()==config()
    if sys.argv[1]=='prepare':
        Path('effective.nml').write_text(config(64))
        prepare(Path(sys.argv[2]),True,64,last=11,mesh=17)
        assert Path('target.xyz').read_bytes()==(prior/'target.xyz').read_bytes()
    else:
        assert sys.argv[1]=='analyze'
        run(64)
        before = json.loads((prior/'evolution.json').read_text())
        after = json.loads(Path('evolution.json').read_text())
        for key in ('particle_signature','initial_counts','traced_sites'):
            assert before[key]==after[key]
        for k in ('1','2'):
            for field in ('a','bins'):
                assert before['history'][k][field]==after['history'][k][field]
